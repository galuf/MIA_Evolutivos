package hypernetwork;

import hypernetwork.io.FileMag04;
import hypernetwork.model.AS;
import hypernetwork.model.ArrayAux;
import hypernetwork.model.GlobalData;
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
import java.util.Comparator;
import java.util.List;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

/**
 * Memetic algorithm: islands that learn with hypertrainp, and a genetic step between them.
 *
 * <ol>
 * <li>Each of the {@code #islands} islands runs hypertrainp on its own organism for
 *     {@code #interval} epochs, at the same time, one task per island on a fixed thread pool.
 *     Every epoch it makes {@code #population - 1} mutants of its organism and keeps the
 *     best one (a mutant that ties replaces it), exactly as hypertrainp.</li>
 * <li>The best organism of every island forms a population of {@code #islands}. It goes
 *     through one generation of a genetic algorithm, as in hypertrainga: the best ones are
 *     kept unchanged (elitism), the others are made by tournament selection, cell-by-cell
 *     uniform crossover and mutation.</li>
 * <li>The new organisms become the starting organisms of the islands, and step 1 begins again.</li>
 * </ol>
 *
 * <p>The best organism ever found is kept apart, so a genetic step that makes worse
 * children never loses it. The run stops when an island reaches the minimal error or
 * the epochs run out.
 *
 * <p>Usage: parameter_file input_file #epochs result_file #population #islands #interval
 * [1 = display learning]. Selection, crossover and elitism use the same settings as
 * hypertrainga ({@code -Dga.tournament}, {@code -Dga.crossover}, {@code -Dga.elite}).
 */
public class HyperTrainPMemetic {

    public static void main(String[] args) {
        new HyperTrainPMemetic().run(args);
    }

    private AS[] inputV, desiredV;
    private int npop;

    /** One island: a hypertrainp with its own random generator and working data. */
    final class Island {
        final CRan32 r;
        final GlobalData g;
        final Organism best = new Organism();
        final Organism work = new Organism();
        final Organism cand = new Organism();
        final ArrayAux[] aux;
        final AS[] out;
        double fitness = Double.NaN;
        long evaluations;
        boolean solved;
        int epochsRun;
        double[] history;

        Island(Organism base, GlobalData gd, CRan32 r) {
            this.r = r;
            this.g = gd.copy();
            SimFunc04.createCopyOrganism(best, base);
            SimFunc04.createCopyOrganism(work, base);
            SimFunc04.createCopyOrganism(cand, base);
            aux = new ArrayAux[g.totalNumberOfMolecules + 1];
            out = new AS[g.nInputV + 1];
        }

        double evaluate(Organism o) {
            SimFunc04.fillRelationArray(o, g, aux);
            SimFunc04.setMoleculesInitial(o, aux);
            SimFunc04.setCountersInitial(o);
            evaluations++;
            return SimFunc04.epochPop(o, g, inputV, out, desiredV, r, aux, Constants.TRAIN);
        }

        /** One hypertrainp epoch: the organism and npop-1 mutants of it, keep the best (ties go to the later one). */
        void epoch(int epochNumber) {
            g.actualIter = epochNumber;
            double current = evaluate(best);
            boolean improved = false;
            for (int p = 1; p < npop; p++) {
                SimFunc04.justCopyOrganism(work, best);
                mutate(work, g, r);
                double f = evaluate(work);
                if (current <= f) {
                    current = f;
                    SimFunc04.justCopyOrganism(cand, work);
                    improved = true;
                }
            }
            if (improved) SimFunc04.justCopyOrganism(best, cand);
            fitness = current;
            if ((1.0 - fitness) < g.minimalGlobalError) solved = true;
        }

        Callable<Void> block(int first, int count) {
            return () -> {
                history = new double[count];
                epochsRun = 0;
                for (int k = 0; k < count && !solved; k++) {
                    epoch(first + k);
                    history[k] = fitness;
                    epochsRun++;
                }
                return null;
            };
        }

        /** Starts the island again from a new organism; its fitness is measured in its next epoch. */
        void restartFrom(Organism o) {
            SimFunc04.justCopyOrganism(best, o);
            fitness = Double.NaN;
        }
    }

    /** A member of the population of the genetic step: a copy of an island's best organism. */
    private record Member(Organism org, double fitness, int island) {
    }

    static void mutate(Organism o, GlobalData g, CRan32 r) {
        int n;
        do {
            n = SimFunc04.changeMolStructureProb(o, g, r);
        } while (n == 0);
        SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, o, g);
        SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, o, g);
    }

    static Member tournament(List<Member> pop, CRan32 r) {
        Member win = null;
        for (int t = 0; t < HyperTrainGA.TOURNAMENT; t++) {
            Member c = pop.get((int) r.next(0, pop.size() - 1));
            if (win == null || c.fitness() > win.fitness()) win = c;
        }
        return win;
    }

    /** Uniform crossover by cell: every cell comes whole from one of the two parents. */
    static void crossover(Organism child, Organism a, Organism b, GlobalData g, CRan32 r) {
        SimFunc04.justCopyOrganism(child, a);
        for (int c = 1; c <= child.ncells; c++) {
            if (r.next(1, 1000) <= 500) {
                for (int m = 1; m <= child.ocells[c].cellNMolec; m++) {
                    child.ocells[c].mols[m].molShape = b.ocells[c].mols[m].molShape;
                    child.ocells[c].mols[m].rActivation = b.ocells[c].mols[m].rActivation;
                    child.ocells[c].mols[m].rInhibition = b.ocells[c].mols[m].rInhibition;
                }
            }
        }
        SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, child, g);
        SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, child, g);
    }

    public void run(String[] args) {
        long initime = System.currentTimeMillis() / 1000L;
        String mytime1 = CFormat.asctime();
        Organism org = new Organism();
        GlobalData gd = new GlobalData();
        CRan32 rnd = new CRan32(initime, (System.currentTimeMillis() / 1000L) + 999);
        if ((args.length < 7) || (args.length > 8)) {
            Errors.error("Input: parameter_file input_file #epochs result_file #population #islands #interval [Optional: 1 =display learning]");
        }
        gd.actualIter = 1;
        gd.nIter = Integer.parseInt(args[2]);
        if (gd.nIter <= 0) Errors.error("Number of iterations should be > 0");
        FileMag04.readParametersFile(args[0], org, gd, rnd);

        int cc = Programs.readFirstInt(args[1]);
        if (cc <= 0) Errors.error("Number of input vectors should be greather than zero ");
        gd.nInputV = cc;
        npop = Integer.parseInt(args[4]);
        if (npop < 2) Errors.error("Population should be >= 2");
        int nIslands = Integer.parseInt(args[5]);
        int interval = Integer.parseInt(args[6]);
        if (nIslands < 2) Errors.error("Number of islands should be >= 2");
        if (interval <= 0) Errors.error("Interval should be > 0");
        if (gd.shapeSize > Constants.MAX_MOLECULE_DOMAIN) Errors.error("Molecule domain too long. Increase max_molecule_domain constant.");
        gd.lookat = (args.length == 8) ? Integer.parseInt(args[7]) : 0;
        if ((gd.lookat > 1) || (gd.lookat < 0)) Errors.error("Optional plotting parameter should be 0 or 1.");

        inputV = new AS[cc + 1];
        desiredV = new AS[cc + 1];
        FileMag04.readInputFile(args[1], inputV, desiredV, gd);
        gd.gError = 0.0;
        gd.gErrorStep = 0.0;
        gd.cTime = 0;
        gd.nTry = 1;
        // Same start as hypertrainp
        SimFunc04.warmingUpRandom(rnd);
        SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, org, gd);
        SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, org, gd);
        SimFunc04.setReadoutMoleculesRandom(org, rnd);
        SimFunc04.setInhibitorMolecules(org, gd, rnd);

        // Island 1 continues with the main generator; the others, and the genetic step, get their own,
        // seeded from the parameter-file seeds, as in hypertrainpi.
        List<Island> islands = new ArrayList<>(nIslands);
        for (int k = 0; k < nIslands; k++) islands.add(new Island(org, gd, k == 0 ? rnd : derived(gd, k)));
        CRan32 gaRnd = derived(gd, nIslands);
        GlobalData gaData = gd.copy();
        int elites = Math.max(1, (int) Math.round(nIslands * HyperTrainGA.ELITE_SHARE));

        Organism bestEver = new Organism();
        SimFunc04.createCopyOrganism(bestEver, org);
        double bestFitness = -1;

        ExecutorService pool = Executors.newFixedThreadPool(Math.min(nIslands, Runtime.getRuntime().availableProcessors()));
        List<String> rows = new ArrayList<>();
        int finalEpoch = gd.nIter;
        int gaSteps = 0;
        boolean solved = false;
        if (gd.lookat == 1) {
            StringBuilder h = new StringBuilder("#Epoch");
            for (int k = 1; k <= nIslands; k++) h.append("\tisland").append(k);
            System.out.println(h.append("\t-> best"));
        }
        try {
            int epoch = 1;
            while (epoch <= gd.nIter && !solved) {
                int count = Math.min(interval, gd.nIter - epoch + 1);
                List<Callable<Void>> tasks = new ArrayList<>(nIslands);
                for (Island is : islands) tasks.add(is.block(epoch, count));
                for (Future<Void> f : pool.invokeAll(tasks)) f.get();

                for (Island is : islands) {
                    if (is.fitness > bestFitness) {
                        bestFitness = is.fitness;
                        SimFunc04.justCopyOrganism(bestEver, is.best);
                    }
                }
                double before = rows.isEmpty() ? -1 : Double.parseDouble(rows.get(rows.size() - 1).split("\t")[1]);
                for (int k = 0; k < count; k++) {
                    double rowBest = before;
                    StringBuilder line = new StringBuilder().append(epoch + k);
                    for (Island is : islands) {
                        double v = is.history[Math.min(k, is.epochsRun - 1)];
                        rowBest = Math.max(rowBest, v);
                        line.append('\t').append(CFormat.g(v, 2));
                    }
                    before = rowBest;
                    rows.add(CFormat.g(epoch + k) + "\t" + CFormat.g(rowBest));
                    if (gd.lookat == 1) System.out.println(line.append("\t->").append(CFormat.g(rowBest, 2)));
                    if ((1.0 - rowBest) < gd.minimalGlobalError) {
                        solved = true;
                        finalEpoch = epoch + k;
                        break;
                    }
                }
                epoch += count;
                gd.actualIter = Math.min(epoch - 1, gd.nIter);
                gd.gError = bestFitness;
                FileMag04.saveOrganismFile(args, bestEver, gd);

                // Genetic step on the islands' best organisms; the children restart the islands
                if (!solved && epoch <= gd.nIter) {
                    List<Member> pop = new ArrayList<>(nIslands);
                    for (int k = 0; k < nIslands; k++) {
                        Organism copy = new Organism();
                        SimFunc04.createCopyOrganism(copy, islands.get(k).best);
                        pop.add(new Member(copy, islands.get(k).fitness, k));
                    }
                    List<Member> ranked = new ArrayList<>(pop);
                    ranked.sort(Comparator.comparingDouble(Member::fitness).reversed());
                    List<Organism> next = new ArrayList<>(nIslands);
                    for (int e = 0; e < elites; e++) next.add(ranked.get(e).org());
                    while (next.size() < nIslands) {
                        Member a = tournament(pop, gaRnd);
                        Organism child = new Organism();
                        SimFunc04.createCopyOrganism(child, a.org());
                        if (gaRnd.next(1, 1000) <= HyperTrainGA.CROSSOVER_RATE * 1000) {
                            Member b = tournament(pop, gaRnd);
                            for (int t = 0; t < 5 && b.island() == a.island(); t++) b = tournament(pop, gaRnd);
                            crossover(child, a.org(), b.org(), gaData, gaRnd);
                        }
                        mutate(child, gaData, gaRnd);
                        next.add(child);
                    }
                    for (int k = 0; k < nIslands; k++) islands.get(k).restartFrom(next.get(k));
                    gaSteps++;
                    if (gd.lookat == 1) System.out.println("# genetic step " + gaSteps + ": the islands start again from the children");
                }
            }
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            Errors.error("Interrupted");
        } catch (ExecutionException e) {
            throw new IllegalStateException(e.getCause());
        } finally {
            pool.shutdown();
        }
        if (solved) System.err.println("\t -- OK! ");
        gd.actualIter = finalEpoch;
        gd.gError = bestFitness;
        FileMag04.saveOrganismFile(args, bestEver, gd);

        long evaluations = 0;
        for (Island is : islands) evaluations += is.evaluations;
        long ntime = System.currentTimeMillis() / 1000L - initime;
        try (BufferedWriter out = Files.newBufferedWriter(Path.of(args[3]), StandardCharsets.UTF_8)) {
            for (String row : rows) {
                out.write(row);
                out.newLine();
            }
            out.write("## No. organisms: " + npop); out.newLine();
            out.write("## Islands      : " + nIslands + ", genetic step every " + interval + " epochs, " + gaSteps + " steps"); out.newLine();
            out.write("## Evaluations  : " + evaluations); out.newLine();
            out.write("## Seeds        : " + gd.seed1 + ", " + gd.seed2); out.newLine();
            out.write("## Runtime      : " + ntime / 3600 + "h " + (ntime % 3600) / 60 + "m " + ntime % 60 + "s."); out.newLine();
            out.write("## Started at   : " + mytime1); out.newLine();
            out.write("## Ended at     : " + CFormat.asctime()); out.newLine();
        } catch (IOException e) {
            Errors.error("Error opening results file");
        }
    }

    /** The same derived seeds as hypertrainpi's islands. */
    static CRan32 derived(GlobalData gd, int k) {
        long s1 = 1 + Math.floorMod(gd.seed1 * 31 + 7919L * k, 2147483561L);
        long s2 = 1 + Math.floorMod(gd.seed2 * 17 + 104729L * k, 2147483397L);
        CRan32 r = new CRan32(s1, s2);
        SimFunc04.warmingUpRandom(r);
        return r;
    }
}
