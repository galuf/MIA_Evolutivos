package hypernetwork;

import hypernetwork.HyperTrainGA.Genome;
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
import java.util.List;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.ExecutorService;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;

/**
 * Island model built on hypertrainga.
 *
 * <p>Each island is a complete hypertrainga with its own population of {@code #population}
 * organisms that it keeps from one generation to the next: elitism, tournament selection,
 * cell-by-cell uniform crossover, mutation, adaptive mutation on stagnation, immigrants and
 * a fitness cache. The islands run at the same time, one task per island on a fixed thread
 * pool, and each has its own random generator, working organism, auxiliary array, global
 * data and cache.
 *
 * <p>Every {@code #migration_interval} generations the islands migrate in a ring: island k
 * sends copies of its best {@code ga.migrants} organisms (1 by default) to island k+1, where
 * they replace the worst ones. From then on they take part in tournaments and crossover
 * like any other member of the population.
 *
 * <p>Usage: parameter_file input_file #epochs result_file #population #islands
 * #migration_interval [1 = display learning]. With 1 island the run is the same as
 * hypertrainga's with the same seeds.
 */
public class HyperTrainGAIslands {

    static final int MIGRANTS = (int) HyperTrainGA.dbl("migrants", 1);

    public static void main(String[] args) {
        new HyperTrainGAIslands().run(args);
    }

    private int npop;
    private int elites;
    private int immigrants;

    /** One island: a hypertrainga engine plus the state its run loop keeps between generations. */
    final class Island {
        final HyperTrainGA ga = new HyperTrainGA();
        List<Genome> pop;
        double best = -1;
        Genome bestG;
        int stagnation;
        float mutation;
        boolean solved;
        int generationsRun;
        double[] history;

        Island(Organism base, GlobalData gd, CRan32 r, int[] cellStart, AS[] inputV, AS[] desiredV) {
            ga.gd = gd.copy();
            ga.rnd = r;
            ga.scratch = new Organism();
            SimFunc04.createCopyOrganism(ga.scratch, base);
            ga.cellStart = cellStart;
            ga.inputV = inputV;
            ga.desiredV = desiredV;
            ga.outputV = new AS[gd.nInputV + 1];
            ga.aOrg = new ArrayAux[gd.totalNumberOfMolecules + 1];
            mutation = ga.gd.mutationRateMolCell;
        }

        /** Initial population, as in hypertrainga: the base organism and successive heavy mutations of it. */
        void start(Organism base) {
            pop = new ArrayList<>(npop);
            Genome g = ga.fromOrganism(base);
            pop.add(g);
            ga.gd.mutationRateMolCell = 100;
            for (int p = 1; p < npop; p++) {
                g = ga.mutate(g, ga.rnd, ga.scratch);
                pop.add(g);
            }
            ga.gd.mutationRateMolCell = mutation;
            ga.evaluateAll(pop);
        }

        /** One generation of hypertrainga's loop. Returns false when the island stops (solved or out of evaluations). */
        boolean generation(int i) {
            GlobalData gd = ga.gd;
            gd.actualIter = i;
            HyperTrainGA.rank(pop);
            Genome top = pop.get(0);
            if (top.fitness > best) {
                best = top.fitness;
                bestG = top;
                stagnation = 0;
                gd.mutationRateMolCell = mutation;
                gd.gError = best;
            }
            stagnation++;
            if (stagnation % HyperTrainGA.ADAPT_EVERY == 0 && best <= 0.95) gd.mutationRateMolCell += (float) (1 - best);
            if ((1.0 - best) < gd.minimalGlobalError) {
                solved = true;
                return false;
            }
            if (HyperTrainGA.MAX_EVALUATIONS > 0 && ga.evaluations >= HyperTrainGA.MAX_EVALUATIONS) return false;

            List<Genome> next = new ArrayList<>(npop);
            for (int e = 0; e < elites; e++) next.add(pop.get(e));
            next.addAll(ga.breed(pop, npop - elites, i));
            if (stagnation % HyperTrainGA.IMMIGRANT_EVERY == 0) {
                float keep = gd.mutationRateMolCell;
                gd.mutationRateMolCell = 100;
                for (int k = 0; k < immigrants; k++) {
                    Genome im = ga.mutate(bestG, ga.rnd, ga.scratch);
                    im.born = i;
                    next.set(npop - 1 - k, im);
                }
                gd.mutationRateMolCell = keep;
            }
            ga.evaluateAll(next);
            pop = next;
            return true;
        }

        /** Runs up to {@code count} generations from {@code first}; history[k] is the island's best after generation first+k. */
        Callable<Void> block(int first, int count) {
            return () -> {
                history = new double[count];
                generationsRun = 0;
                boolean going = !solved;
                for (int k = 0; k < count && going; k++) {
                    going = generation(first + k);
                    history[k] = best;
                    generationsRun++;
                }
                return null;
            };
        }

        /** Copies of the island's best organisms, best first. */
        List<Genome> emigrants() {
            List<Genome> sorted = new ArrayList<>(pop);
            HyperTrainGA.rank(sorted);
            List<Genome> out = new ArrayList<>(MIGRANTS);
            for (int k = 0; k < Math.min(MIGRANTS, sorted.size()); k++) out.add(sorted.get(k).copy());
            return out;
        }

        /** The migrants take the places of the island's worst organisms. */
        void receive(List<Genome> migrants, int generation) {
            HyperTrainGA.rank(pop);
            for (int k = 0; k < migrants.size(); k++) {
                Genome m = migrants.get(k).copy();
                m.born = generation;
                pop.set(pop.size() - 1 - k, m);
                ga.cache.put(m.key(), m.fitness);
            }
        }
    }

    public void run(String[] args) {
        long initime = System.currentTimeMillis() / 1000L;
        String mytime1 = CFormat.asctime();
        Organism org = new Organism();
        GlobalData gd = new GlobalData();
        CRan32 rnd = new CRan32(initime, initime + 999);
        if ((args.length < 7) || (args.length > 8))
            Errors.error("Input: parameter_file input_file #epochs result_file #population #islands #migration_interval [Optional: 1 =display learning]");

        gd.actualIter = 1;
        gd.nIter = Integer.parseInt(args[2]);
        if (gd.nIter <= 0) Errors.error("Number of iterations should be > 0");
        FileMag04.readParametersFile(args[0], org, gd, rnd);

        int cc = Programs.readFirstInt(args[1]);
        if (cc <= 0) Errors.error("Number of input vectors should be greather than zero ");
        gd.nInputV = cc;
        npop = Integer.parseInt(args[4]);
        if (npop < 4) Errors.error("Population should be >= 4");
        if (npop > 2000) Errors.error("Population should be <= ", 2000);
        int nIslands = Integer.parseInt(args[5]);
        int interval = Integer.parseInt(args[6]);
        if (nIslands <= 0) Errors.error("Number of islands should be > 0");
        if (interval <= 0) Errors.error("Migration interval should be > 0");
        if (MIGRANTS < 1 || MIGRANTS >= npop) Errors.error("ga.migrants should be between 1 and #population - 1");
        gd.lookat = (args.length == 8) ? Integer.parseInt(args[7]) : 0;
        if ((gd.lookat > 1) || (gd.lookat < 0)) Errors.error("Optional plotting parameter should be 0 or 1.");

        AS[] inputV = new AS[cc + 1];
        AS[] desiredV = new AS[cc + 1];
        FileMag04.readInputFile(args[1], inputV, desiredV, gd);
        gd.gError = 0.0;
        gd.gErrorStep = 0.0;
        gd.cTime = 0;
        gd.nTry = 1;

        // Same start as hypertrainga
        SimFunc04.warmingUpRandom(rnd);
        SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, org, gd);
        SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, org, gd);
        SimFunc04.setReadoutMoleculesRandom(org, rnd);
        SimFunc04.setInhibitorMolecules(org, gd, rnd);
        int[] cellStart = new int[org.ncells + 2];
        int m = 0;
        for (int c = 1; c <= org.ncells; c++) {
            cellStart[c] = m;
            m += org.ocells[c].cellNMolec;
        }
        cellStart[org.ncells + 1] = m;
        elites = Math.max(1, (int) Math.round(npop * HyperTrainGA.ELITE_SHARE));
        immigrants = Math.max(1, (int) Math.round(npop * HyperTrainGA.IMMIGRANT_SHARE));

        // Island 1 continues with the main generator (so 1 island = hypertrainga); the others get
        // their own, seeded from the parameter-file seeds and the island number, as in hypertrainpi.
        List<Island> islands = new ArrayList<>(nIslands);
        for (int k = 0; k < nIslands; k++) {
            CRan32 r;
            if (k == 0) {
                r = rnd;
            } else {
                long s1 = 1 + Math.floorMod(gd.seed1 * 31 + 7919L * k, 2147483561L);
                long s2 = 1 + Math.floorMod(gd.seed2 * 17 + 104729L * k, 2147483397L);
                r = new CRan32(s1, s2);
                SimFunc04.warmingUpRandom(r);
            }
            islands.add(new Island(org, gd, r, cellStart, inputV, desiredV));
        }

        ExecutorService pool = Executors.newFixedThreadPool(Math.min(nIslands, Runtime.getRuntime().availableProcessors()));
        List<String> rows = new ArrayList<>();
        int finalGeneration = gd.nIter;
        long migrations = 0;
        boolean solved = false;
        try {
            List<Callable<Void>> starts = new ArrayList<>(nIslands);
            for (Island is : islands) starts.add(() -> {
                is.start(org);
                return null;
            });
            for (Future<Void> f : pool.invokeAll(starts)) f.get();

            if (gd.lookat == 1) {
                StringBuilder h = new StringBuilder("#Epoch");
                for (int k = 1; k <= nIslands; k++) h.append("\tisland").append(k);
                System.out.println(h.append("\t-> best \t evaluations"));
            }
            int gen = 1;
            boolean going = true;
            while (gen <= gd.nIter && going) {
                int count = Math.min(interval, gd.nIter - gen + 1);
                List<Callable<Void>> tasks = new ArrayList<>(nIslands);
                for (Island is : islands) tasks.add(is.block(gen, count));
                for (Future<Void> f : pool.invokeAll(tasks)) f.get();

                long evals = 0;
                for (Island is : islands) evals += is.ga.evaluations;
                boolean anyRunning = false;
                for (int k = 0; k < count; k++) {
                    double rowBest = -1;
                    StringBuilder line = new StringBuilder().append(gen + k);
                    for (Island is : islands) {
                        if (is.generationsRun == 0) continue;
                        double v = is.history[Math.min(k, is.generationsRun - 1)];
                        rowBest = Math.max(rowBest, v);
                        line.append('\t').append(CFormat.g(v, 2));
                    }
                    if (rowBest < 0) break;
                    rows.add(CFormat.g(gen + k) + "\t" + CFormat.g(rowBest));
                    if (gd.lookat == 1) System.out.println(line.append("\t->").append(CFormat.g(rowBest, 2)).append('\t').append(evals));
                    if ((1.0 - rowBest) < gd.minimalGlobalError) {
                        solved = true;
                        finalGeneration = gen + k;
                        break;
                    }
                }
                for (Island is : islands) if (is.generationsRun == count && !is.solved) anyRunning = true;
                going = !solved && anyRunning;
                gen += count;

                if (going && nIslands > 1 && gen <= gd.nIter) {
                    List<List<Genome>> out = new ArrayList<>(nIslands);
                    for (Island is : islands) out.add(is.emigrants());
                    for (int k = 0; k < nIslands; k++) islands.get(k).receive(out.get(Math.floorMod(k - 1, nIslands)), gen);
                    migrations++;
                }
            }
            if (!solved && !going) finalGeneration = Math.min(gen - 1, gd.nIter);
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            Errors.error("Interrupted");
        } catch (ExecutionException e) {
            throw new IllegalStateException(e.getCause());
        } finally {
            pool.shutdown();
        }
        if (solved) System.err.println("\t -- OK! ");

        Island top = islands.get(0);
        for (Island is : islands) if (is.best > top.best) top = is;
        if (top.bestG != null) {
            gd.actualIter = finalGeneration;
            gd.gError = top.best;
            FileMag04.saveOrganismFile(args, top.ga.toOrganism(top.bestG), gd);
        }

        long evaluations = 0;
        for (Island is : islands) evaluations += is.ga.evaluations;
        long ntime = System.currentTimeMillis() / 1000L - initime;
        try (BufferedWriter out = Files.newBufferedWriter(Path.of(args[3]), StandardCharsets.UTF_8)) {
            for (String row : rows) {
                out.write(row);
                out.newLine();
            }
            out.write("## No. organisms: " + npop); out.newLine();
            out.write("## Islands      : " + nIslands + ", migration every " + interval + " generations, "
                    + MIGRANTS + " migrant(s), " + migrations + " migrations"); out.newLine();
            out.write("## Island best  :");
            for (Island is : islands) out.write(" " + CFormat.g(is.best));
            out.newLine();
            out.write("## Seeds        : " + gd.seed1 + ", " + gd.seed2); out.newLine();
            out.write("## Evaluations  : " + evaluations); out.newLine();
            out.write("## Runtime      : " + (ntime / 3600) + "h " + (ntime % 3600 / 60) + "m " + (ntime % 60) + "s."); out.newLine();
            out.write("## Started at   : " + mytime1); out.newLine();
            out.write("## Ended at     : " + CFormat.asctime()); out.newLine();
        } catch (IOException e) {
            Errors.error("Error opening results file");
        }
    }
}
