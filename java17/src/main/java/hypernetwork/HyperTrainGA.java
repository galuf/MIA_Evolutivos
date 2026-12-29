package hypernetwork;

import hypernetwork.io.FileMag04;
import hypernetwork.model.AS;
import hypernetwork.model.ArrayAux;
import hypernetwork.model.GlobalData;
import hypernetwork.model.Molecule;
import hypernetwork.model.Organism;
import hypernetwork.sim.SimFunc04;
import hypernetwork.util.CFormat;
import hypernetwork.util.Errors;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Genetic algorithm based on "Seminario 2 Codigos/Seminario 2/hypertrainp2_4.cc"
 * (elitism, 60% mutation, 20% crossover, roulette wheel, adaptive mutation),
 * with operators that need fewer fitness evaluations:
 *
 * <ul>
 *   <li><b>Fitness cache.</b> A simulation is deterministic, so an organism that was
 *   already evaluated (an elite that passes unchanged, or a child identical to a known
 *   organism) is not simulated again. hypertrainp2_4 re-evaluates every organism on every epoch.</li>
 *   <li><b>Tournament selection</b> (size {@link #TOURNAMENT}) in place of the roulette wheel.
 *   Fitness values here are all between 0.5 and 1, so a roulette gives almost the same
 *   chance to every organism; a tournament keeps a steady pressure toward the best.</li>
 *   <li><b>Uniform crossover by cell.</b> Each cell of the child comes whole from one parent,
 *   so the molecules that work together inside a cell are not split. Two different parents
 *   are always used, and each child gets its own draw.</li>
 *   <li><b>Mutation after crossover.</b> Every child is mutated with the original operator
 *   (change_mol_structure_prob), as in hypertrainp2_4.</li>
 *   <li><b>Neutral drift.</b> On equal fitness the newest organism ranks first, so the search
 *   keeps moving across plateaus, as the single-organism hill climber does.</li>
 *   <li><b>Adaptive mutation</b> as in hypertrainp2_4, plus <b>random immigrants</b>: after
 *   {@link #IMMIGRANT_EVERY} epochs without improvement, the worst {@link #IMMIGRANT_SHARE}
 *   of the population is replaced by heavy mutations of the best organism.</li>
 * </ul>
 *
 * Usage: parameter_file input_file #epochs result_file #population [1 = display learning]
 * It writes the same files as hypertrainp3 (results and parameter_file-organism.txt),
 * so hypertest can evaluate the result. Single-threaded on purpose.
 */
public class HyperTrainGA {

    // Defaults; each can be changed with -Dga.<name>=value (for example -Dga.tournament=2).
    static final double ELITE_SHARE = dbl("elite", 0.10);         // organisms copied unchanged
    static final double CROSSOVER_RATE = dbl("crossover", 0.70);  // children made by crossover, then mutated
    static final int TOURNAMENT = (int) dbl("tournament", 3);
    static final int ADAPT_EVERY = (int) dbl("adapt", 1000);      // as hypertrainp2_4
    static final int IMMIGRANT_EVERY = (int) dbl("immigrantEvery", 2000);
    static final double IMMIGRANT_SHARE = dbl("immigrants", 0.30);
    static final long MAX_EVALUATIONS = (long) dbl("maxEvaluations", 0); // 0 = no limit
    static final int CACHE_SIZE = 50_000;

    static double dbl(String name, double def) {
        String v = System.getProperty("ga." + name);
        return v == null ? def : Double.parseDouble(v);
    }

    public static void main(String[] args) {
        new HyperTrainGA().run(args);
    }

    /** One organism: the three strings of every molecule, in cell/molecule order. */
    static final class Genome {
        final String[] shape, act, inh;
        double fitness = Double.NaN;
        int born;
        String key;

        Genome(int n) {
            shape = new String[n];
            act = new String[n];
            inh = new String[n];
        }

        Genome copy() {
            Genome g = new Genome(shape.length);
            System.arraycopy(shape, 0, g.shape, 0, shape.length);
            System.arraycopy(act, 0, g.act, 0, act.length);
            System.arraycopy(inh, 0, g.inh, 0, inh.length);
            g.fitness = fitness;
            g.born = born;
            g.key = key;
            return g;
        }

        String key() {
            if (key == null) {
                StringBuilder sb = new StringBuilder(shape.length * 3 * 8);
                for (int i = 0; i < shape.length; i++) sb.append(shape[i]).append(act[i]).append(inh[i]);
                key = sb.toString();
            }
            return key;
        }
    }

    Organism scratch;
    int[] cellStart;
    GlobalData gd;
    CRan32 rnd;
    AS[] inputV, desiredV, outputV;
    ArrayAux[] aOrg;
    long evaluations;
    // Time spent in each part of the algorithm (nanoseconds), written at the end of the results file.
    long tSelection, tCrossover, tMutation, tEvaluation;
    final Map<String, Double> cache = new LinkedHashMap<>(1024, 0.75f, true) {
        @Override
        protected boolean removeEldestEntry(Map.Entry<String, Double> e) {
            return size() > CACHE_SIZE;
        }
    };

    public void run(String[] args) {
        long initime = System.currentTimeMillis() / 1000L;
        String mytime1 = CFormat.asctime();
        Organism org = new Organism();
        gd = new GlobalData();
        rnd = new CRan32(initime, initime + 999);
        if ((args.length < 5) || (args.length > 6))
            Errors.error("Input: parameter_file input_file #epochs result_file #population [Optional: 1 =display learning]");

        gd.actualIter = 1;
        gd.nIter = Integer.parseInt(args[2]);
        if (gd.nIter <= 0) Errors.error("Number of iterations should be > 0");
        FileMag04.readParametersFile(args[0], org, gd, rnd);
        aOrg = new ArrayAux[gd.totalNumberOfMolecules + 1];

        int cc = Programs.readFirstInt(args[1]);
        if (cc <= 0) Errors.error("Number of input vectors should be greather than zero ");
        gd.nInputV = cc;
        int npop = Integer.parseInt(args[4]);
        if (npop < 4) Errors.error("Population should be >= 4");
        if (npop > 2000) Errors.error("Population should be <= ", 2000);
        gd.lookat = (args.length == 6) ? Integer.parseInt(args[5]) : 0;
        if ((gd.lookat > 1) || (gd.lookat < 0)) Errors.error("Optional plotting parameter should be 0 or 1.");

        inputV = new AS[cc + 1];
        desiredV = new AS[cc + 1];
        FileMag04.readInputFile(args[1], inputV, desiredV, gd);
        outputV = new AS[gd.nInputV + 1];
        gd.gError = 0.0;
        gd.gErrorStep = 0.0;
        gd.cTime = 0;
        gd.nTry = 1;

        // Same start as hypertrainp2_4
        SimFunc04.warmingUpRandom(rnd);
        SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, org, gd);
        SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, org, gd);
        SimFunc04.setReadoutMoleculesRandom(org, rnd);
        SimFunc04.setInhibitorMolecules(org, gd, rnd);
        scratch = new Organism();
        SimFunc04.createCopyOrganism(scratch, org);
        cellStart = new int[org.ncells + 2];
        int m = 0;
        for (int c = 1; c <= org.ncells; c++) {
            cellStart[c] = m;
            m += org.ocells[c].cellNMolec;
        }
        cellStart[org.ncells + 1] = m;
        setup();

        int elites = Math.max(1, (int) Math.round(npop * ELITE_SHARE));
        int immigrants = Math.max(1, (int) Math.round(npop * IMMIGRANT_SHARE));
        float mutacion = gd.mutationRateMolCell;

        // Initial population: the base organism plus successive heavy mutations (hypertrainp2_4)
        List<Genome> pop = new ArrayList<>(npop);
        Genome base = fromOrganism(org);
        pop.add(base);
        gd.mutationRateMolCell = 100;
        Genome g = base;
        for (int p = 1; p < npop; p++) {
            g = mutate(g, rnd, scratch);
            pop.add(g);
        }
        gd.mutationRateMolCell = mutacion;
        evaluateAll(pop);

        final short lengthResultArray = 100;
        double[][] saveres = new double[lengthResultArray][2];
        int ii = 0;
        int estancamiento = 0;
        double best = -1;
        Genome bestG = null;

        try (BufferedWriter fileResults = Files.newBufferedWriter(Path.of(args[3]), StandardCharsets.UTF_8)) {
            if (gd.lookat == 1)
                System.out.println("#Epoch \t [Population performance, best first] \t -> [best] \t evaluations \t mutation_rate");
            int i;
            boolean done = false;
            for (i = 1; i <= gd.nIter && !done; i++) {
                gd.actualIter = i;
                rank(pop);
                Genome top = pop.get(0);
                if (top.fitness > best) {
                    best = top.fitness;
                    bestG = top;
                    estancamiento = 0;
                    gd.mutationRateMolCell = mutacion;
                    gd.gError = best;
                    FileMag04.saveOrganismFile(args, toOrganism(bestG), gd);
                }
                estancamiento++;
                if (estancamiento % ADAPT_EVERY == 0 && best <= 0.95) gd.mutationRateMolCell += (float) (1 - best);

                saveres[ii][0] = i;
                saveres[ii][1] = best;
                ii++;
                if (ii >= lengthResultArray) {
                    for (int ll = 0; ll < ii; ll++) writeRow(fileResults, saveres[ll]);
                    ii = 0;
                }
                if (gd.lookat == 1) {
                    // Like hypertrainp2: the performance of every organism (here sorted, best first),
                    // then the best one, the simulations done so far and the mutation rate.
                    StringBuilder line = new StringBuilder().append(i).append('\t');
                    for (Genome x : pop) line.append(String.format("%2s", CFormat.g(x.fitness, 2))).append('\t');
                    line.append("->").append(CFormat.g(best, 2)).append('\t').append(evaluations)
                            .append('\t').append(CFormat.g(gd.mutationRateMolCell));
                    System.out.println(line);
                }
                if ((1.0 - best) < gd.minimalGlobalError) {
                    System.err.println("\t -- OK! ");
                    done = true;
                    break;
                }
                if (MAX_EVALUATIONS > 0 && evaluations >= MAX_EVALUATIONS) break;

                // Next generation
                List<Genome> next = new ArrayList<>(npop);
                for (int e = 0; e < elites; e++) next.add(pop.get(e));
                next.addAll(breed(pop, npop - elites, i));
                if (estancamiento % IMMIGRANT_EVERY == 0) {
                    // Random immigrants: replace the worst ones with heavy mutations of the best
                    float keep = gd.mutationRateMolCell;
                    gd.mutationRateMolCell = 100;
                    for (int k = 0; k < immigrants; k++) {
                        Genome im = mutate(bestG, rnd, scratch);
                        im.born = i;
                        next.set(npop - 1 - k, im);
                    }
                    gd.mutationRateMolCell = keep;
                }
                evaluateAll(next);
                pop = next;
            }
            if (bestG != null) {
                gd.actualIter = Math.min(i, gd.nIter);
                gd.gError = best;
                FileMag04.saveOrganismFile(args, toOrganism(bestG), gd);
            }
            for (int ll = 0; ll < ii; ll++) writeRow(fileResults, saveres[ll]);

            long fintime = System.currentTimeMillis() / 1000L;
            int ntime = (int) (fintime - initime);
            fileResults.write("## No. organisms: " + npop); fileResults.newLine();
            fileResults.write("## Seeds        : " + gd.seed1 + ", " + gd.seed2); fileResults.newLine();
            fileResults.write("## Evaluations  : " + evaluations); fileResults.newLine();
            collectTimes();
            fileResults.write("## Time (ms)    : evaluation " + ms(tEvaluation) + ", selection " + ms(tSelection)
                    + ", crossover " + ms(tCrossover) + ", mutation " + ms(tMutation)); fileResults.newLine();
            fileResults.write("## Runtime      : " + (ntime / 3600) + "h " + (ntime % 3600 / 60) + "m " + (ntime % 60) + "s."); fileResults.newLine();
            fileResults.write("## Started at   : " + mytime1); fileResults.newLine();
            fileResults.write("## Ended at     : " + CFormat.asctime()); fileResults.newLine();
        } catch (IOException e) {
            Errors.error("Error opening results file");
        } finally {
            finish();
        }
    }

    /** Called once the base organism is ready; the parallel version starts its threads here. */
    void setup() {
    }

    /** Called before the times are written; the parallel version adds its threads' times here. */
    void collectTimes() {
    }

    /** Called at the end of the run; the parallel version stops its threads here. */
    void finish() {
    }

    static String ms(long nanos) {
        return Long.toString(nanos / 1_000_000);
    }

    /**
     * Makes {@code count} children: tournament selection, crossover (with probability
     * {@link #CROSSOVER_RATE}) and mutation. Sequential, with the main random generator.
     */
    List<Genome> breed(List<Genome> pop, int count, int epoch) {
        List<Genome> kids = new ArrayList<>(count);
        for (int n = 0; n < count; n++) {
            kids.add(makeChild(pop, epoch, rnd, scratch, null));
        }
        return kids;
    }

    /** One child. {@code times} (selection, crossover, mutation) is used by the parallel version; null adds to the fields. */
    Genome makeChild(List<Genome> pop, int epoch, CRan32 r, Organism s, long[] times) {
        long t0 = System.nanoTime();
        Genome a = tournament(pop, r);
        Genome child;
        boolean cross = r.next(1, 1000) <= CROSSOVER_RATE * 1000;
        Genome b = null;
        if (cross) {
            b = tournament(pop, r);
            for (int t = 0; t < 5 && b.key().equals(a.key()); t++) b = tournament(pop, r);
        }
        long t1 = System.nanoTime();
        if (cross) {
            child = crossover(a, b, r);
        } else {
            child = a.copy();
            child.key = null;
        }
        long t2 = System.nanoTime();
        child = mutate(child, r, s);
        child.born = epoch;
        long t3 = System.nanoTime();
        if (times == null) {
            tSelection += t1 - t0;
            tCrossover += t2 - t1;
            tMutation += t3 - t2;
        } else {
            times[0] += t1 - t0;
            times[1] += t2 - t1;
            times[2] += t3 - t2;
        }
        return child;
    }

    /** Evaluates every organism whose fitness is unknown. Sequential. */
    void evaluateAll(List<Genome> gs) {
        long t0 = System.nanoTime();
        for (Genome x : gs) evaluate(x);
        tEvaluation += System.nanoTime() - t0;
    }

    /** Best first; on equal fitness the newest organism first (neutral drift). */
    static void rank(List<Genome> pop) {
        pop.sort((x, y) -> {
            int c = Double.compare(y.fitness, x.fitness);
            return c != 0 ? c : Integer.compare(y.born, x.born);
        });
    }

    Genome tournament(List<Genome> pop, CRan32 r) {
        Genome win = null;
        for (int t = 0; t < TOURNAMENT; t++) {
            Genome c = pop.get((int) r.next(0, pop.size() - 1));
            if (win == null || c.fitness > win.fitness || (c.fitness == win.fitness && c.born > win.born)) win = c;
        }
        return win;
    }

    /** Uniform crossover by cell: every cell comes whole from one of the two parents. */
    Genome crossover(Genome a, Genome b, CRan32 r) {
        Genome child = a.copy();
        child.key = null;
        child.fitness = Double.NaN;
        for (int c = 1; c < cellStart.length - 1; c++) {
            if (r.next(1, 2) == 2) {
                for (int k = cellStart[c]; k < cellStart[c + 1]; k++) {
                    child.shape[k] = b.shape[k];
                    child.act[k] = b.act[k];
                    child.inh[k] = b.inh[k];
                }
            }
        }
        return child;
    }

    /** The original operator: change_mol_structure_prob until at least one molecule is chosen. */
    Genome mutate(Genome g, CRan32 r, Organism s) {
        toOrganism(g, s);
        int n;
        do {
            n = SimFunc04.changeMolStructureProb(s, gd, r);
        } while (n == 0);
        SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, s, gd);
        SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, s, gd);
        Genome out = fromOrganism(s);
        out.born = g.born;
        return out;
    }

    void evaluate(Genome g) {
        if (!Double.isNaN(g.fitness)) return;
        Double known = cache.get(g.key());
        if (known != null) {
            g.fitness = known;
            return;
        }
        toOrganism(g);
        SimFunc04.fillRelationArray(scratch, gd, aOrg);
        SimFunc04.setMoleculesInitial(scratch, aOrg);
        SimFunc04.setCountersInitial(scratch);
        g.fitness = SimFunc04.epochPop(scratch, gd, inputV, outputV, desiredV, rnd, aOrg, Constants.TRAIN);
        evaluations++;
        cache.put(g.key(), g.fitness);
    }

    Genome fromOrganism(Organism o) {
        Genome g = new Genome(gd.totalNumberOfMolecules);
        int k = 0;
        for (int c = 1; c <= o.ncells; c++) {
            for (int j = 1; j <= o.ocells[c].cellNMolec; j++, k++) {
                Molecule mol = o.ocells[c].mols[j];
                g.shape[k] = mol.molShape;
                g.act[k] = mol.rActivation;
                g.inh[k] = mol.rInhibition;
            }
        }
        return g;
    }

    Organism toOrganism(Genome g) {
        return toOrganism(g, scratch);
    }

    static Organism toOrganism(Genome g, Organism s) {
        int k = 0;
        for (int c = 1; c <= s.ncells; c++) {
            for (int j = 1; j <= s.ocells[c].cellNMolec; j++, k++) {
                Molecule mol = s.ocells[c].mols[j];
                mol.molShape = g.shape[k];
                mol.rActivation = g.act[k];
                mol.rInhibition = g.inh[k];
            }
        }
        return s;
    }

    private static void writeRow(BufferedWriter out, double[] r) throws IOException {
        out.write(CFormat.g(r[0]) + "\t" + CFormat.g(r[1]));
        out.newLine();
    }
}
