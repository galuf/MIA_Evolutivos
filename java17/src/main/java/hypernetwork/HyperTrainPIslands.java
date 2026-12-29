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
import java.io.OutputStreamWriter;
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
 * Island model built on hypertrainp.
 *
 * <p>Each island is an independent hypertrainp: it keeps its best organism, makes
 * {@code #population - 1} mutants of it every epoch and keeps the best one (a mutant
 * that ties the parent replaces it, as in hypertrainp). The islands run at the same
 * time, one task per island on a fixed thread pool, and each has its own random
 * generator, organism, auxiliary array and global data.
 *
 * <p>Every {@code migration_interval} epochs the islands stop and migrate in a ring:
 * island k receives a copy of the best organism of island k-1. The island then makes a
 * child by uniform crossover of its own organism and the migrant, cell by cell, and keeps
 * the best of the three (its own organism wins ties).
 *
 * <p>Usage: parameter_file input_file #epochs result_file #population #islands
 * #migration_interval [1 = display learning], where #population is the size of each
 * island's hypertrainp population. With 1 island the run is the same as hypertrainp's
 * with the same seeds.
 */
public class HyperTrainPIslands {

    public static void main(String[] args) {
        new HyperTrainPIslands().run(args);
    }

    // Shared, read-only during the run
    private AS[] inputV, desiredV;
    private int npop;

    /** One island: a hypertrainp with its own random generator and working data. */
    final class Island {
        final int id;
        final CRan32 r;
        final GlobalData g;
        final Organism best = new Organism();
        final Organism work = new Organism();
        final Organism cand = new Organism();
        final ArrayAux[] aux;
        final AS[] out;
        double fitness;
        long evaluations;
        boolean solved;
        int epochsRun;           // epochs run in the current block
        double[] history;        // best fitness at the end of each epoch of the current block

        Island(int id, Organism base, GlobalData gd, CRan32 r) {
            this.id = id;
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

        /** One hypertrainp epoch: the parent and npop-1 mutants of it, keep the best (ties go to the later one). */
        void epoch(int epochNumber) {
            g.actualIter = epochNumber;
            double current = evaluate(best);           // hypertrainp evaluates the parent again too
            boolean improved = false;
            for (int p = 1; p < npop; p++) {
                SimFunc04.justCopyOrganism(work, best);
                int n;
                do {
                    n = SimFunc04.changeMolStructureProb(work, g, r);
                } while (n == 0);
                SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, work, g);
                SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, work, g);
                double f = evaluate(work);
                if (current <= f) {
                    current = f;
                    SimFunc04.justCopyOrganism(cand, work);
                    improved = true;
                }
            }
            if (improved) SimFunc04.justCopyOrganism(best, cand);
            fitness = current;
            g.gErrorStep = current;
            g.gError = current;
            if ((1.0 - fitness) < g.minimalGlobalError) solved = true;
        }

        /** Runs up to {@code count} epochs starting at {@code first}, stopping early if solved. */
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

        /** Receives a migrant: tries the migrant and a cell-by-cell uniform cross with it, keeps the best. */
        void receive(Organism migrant, double migrantFitness) {
            SimFunc04.justCopyOrganism(cand, best);
            for (int c = 1; c <= cand.ncells; c++) {
                if (r.next(1, 1000) <= 500) {
                    for (int m = 1; m <= cand.ocells[c].cellNMolec; m++) {
                        cand.ocells[c].mols[m].molShape = migrant.ocells[c].mols[m].molShape;
                        cand.ocells[c].mols[m].rActivation = migrant.ocells[c].mols[m].rActivation;
                        cand.ocells[c].mols[m].rInhibition = migrant.ocells[c].mols[m].rInhibition;
                    }
                }
            }
            SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, cand, g);
            SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, cand, g);
            double child = evaluate(cand);
            if (migrantFitness > fitness && migrantFitness >= child) {
                SimFunc04.justCopyOrganism(best, migrant);
                fitness = migrantFitness;
            } else if (child > fitness) {
                SimFunc04.justCopyOrganism(best, cand);
                fitness = child;
            }
            if ((1.0 - fitness) < g.minimalGlobalError) solved = true;
        }
    }

    public void run(String[] args) {
        long initime = System.currentTimeMillis() / 1000L;
        String mytime1 = CFormat.asctime();
        Organism org = new Organism();
        GlobalData gd = new GlobalData();
        CRan32 rnd = new CRan32(initime, (System.currentTimeMillis() / 1000L) + 999);
        if ((args.length < 7) || (args.length > 8)) {
            Errors.error("Input: parameter_file input_file #epochs result_file #population #islands #migration_interval [Optional: 1 =display learning]");
        }
        gd.actualIter = 1;
        gd.nIter = Integer.parseInt(args[2]);
        if (gd.nIter <= 0) Errors.error("Number of iterations should be > 0");
        FileMag04.readParametersFile(args[0], org, gd, rnd);
        int nIslands = Integer.parseInt(args[5]);
        int interval = Integer.parseInt(args[6]);
        if (nIslands <= 0) Errors.error("Number of islands should be > 0");
        if (interval <= 0) Errors.error("Migration interval should be > 0");

        int cc = Programs.readFirstInt(args[1]);
        if (cc <= 0) Errors.error("Number of input vectors should be greather than zero ");
        gd.nInputV = cc;
        npop = Integer.parseInt(args[4]);
        if (npop < 2) Errors.error("Population should be >= 2");
        if (gd.shapeSize > Constants.MAX_MOLECULE_DOMAIN) Errors.error("Molecule domain too long. Increase max_molecule_domain constant.");
        gd.lookat = 0;
        if (args.length == 8) gd.lookat = Integer.parseInt(args[7]);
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

        // Island 0 continues with the main generator (so 1 island = hypertrainp); the others get
        // their own generators, seeded from the parameter-file seeds and the island number.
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
            islands.add(new Island(k, org, gd, r));
        }

        int threads = Math.min(nIslands, Runtime.getRuntime().availableProcessors());
        ExecutorService pool = Executors.newFixedThreadPool(threads);
        List<String> rows = new ArrayList<>();
        Island top = islands.get(0);
        double globalBest = -1;
        int epoch = 1;
        boolean solved = false;
        long migrations = 0;
        if (gd.lookat == 1) {
            StringBuilder h = new StringBuilder("#Epoch");
            for (int k = 1; k <= nIslands; k++) h.append("\tisland").append(k);
            System.out.println(h.append("\t-> best"));
        }
        try {
            while (epoch <= gd.nIter && !solved) {
                int count = Math.min(interval, gd.nIter - epoch + 1);
                List<Callable<Void>> tasks = new ArrayList<>(nIslands);
                for (Island is : islands) tasks.add(is.block(epoch, count));
                for (Future<Void> f : pool.invokeAll(tasks)) f.get();

                // Rows of this block: best of all islands at the end of each epoch
                for (int k = 0; k < count; k++) {
                    double rowBest = -1;
                    StringBuilder line = new StringBuilder().append(epoch + k);
                    for (Island is : islands) {
                        double v = k < is.epochsRun ? is.history[k] : is.history[is.epochsRun - 1];
                        rowBest = Math.max(rowBest, v);
                        line.append('\t').append(CFormat.g(v, 2));
                    }
                    if (gd.lookat == 1) System.out.println(line.append("\t->").append(CFormat.g(rowBest, 2)));
                    rows.add(CFormat.g(epoch + k) + "\t" + CFormat.g(rowBest));
                    globalBest = rowBest;
                    if ((1.0 - rowBest) < gd.minimalGlobalError) {
                        solved = true;
                        epoch = epoch + k;
                        break;
                    }
                }
                if (!solved) epoch += count;

                // Migration in a ring, from copies taken before anyone changes
                if (!solved && nIslands > 1 && epoch <= gd.nIter) {
                    Organism[] migrants = new Organism[nIslands];
                    double[] mf = new double[nIslands];
                    for (int k = 0; k < nIslands; k++) {
                        migrants[k] = new Organism();
                        SimFunc04.createCopyOrganism(migrants[k], islands.get(k).best);
                        mf[k] = islands.get(k).fitness;
                    }
                    List<Callable<Void>> mig = new ArrayList<>(nIslands);
                    for (int k = 0; k < nIslands; k++) {
                        final Island is = islands.get(k);
                        final int from = Math.floorMod(k - 1, nIslands);
                        mig.add(() -> {
                            is.receive(migrants[from], mf[from]);
                            return null;
                        });
                    }
                    for (Future<Void> f : pool.invokeAll(mig)) f.get();
                    migrations++;
                }

                for (Island is : islands) if (is.fitness > top.fitness) top = is;
                gd.actualIter = Math.min(epoch, gd.nIter);
                gd.gError = top.fitness;
                FileMag04.saveOrganismFile(args, top.best, gd);
                if (top.solved) solved = true;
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

        long evaluations = 0;
        for (Island is : islands) evaluations += is.evaluations;
        long ntime = System.currentTimeMillis() / 1000L - initime;
        String mytime2 = CFormat.asctime();
        try (BufferedWriter out = new BufferedWriter(new OutputStreamWriter(Files.newOutputStream(Path.of(args[3])), StandardCharsets.UTF_8))) {
            for (String row : rows) {
                out.write(row);
                out.newLine();
            }
            out.write("## No. organisms: " + npop); out.newLine();
            out.write("## Islands      : " + nIslands + ", migration every " + interval + " epochs, " + migrations + " migrations"); out.newLine();
            out.write("## Island best  :");
            for (Island is : islands) out.write(" " + CFormat.g(is.fitness));
            out.newLine();
            out.write("## Evaluations  : " + evaluations); out.newLine();
            out.write("## Seeds        : " + gd.seed1 + ", " + gd.seed2); out.newLine();
            out.write("## Runtime      : " + ntime / 3600 + "h " + (ntime % 3600) / 60 + "m " + ntime % 60 + "s."); out.newLine();
            out.write("## Started at   : " + mytime1); out.newLine();
            out.write("## Ended at     : " + mytime2); out.newLine();
        } catch (IOException e) {
            Errors.error("Error opening results file");
        }
        if (gd.lookat == 1) {
            System.out.println("## Runtime  : " + ntime / 3600 + "h " + (ntime % 3600) / 60 + "m " + ntime % 60 + "s.");
        }
    }
}
