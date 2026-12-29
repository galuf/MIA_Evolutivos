package hypernetwork;

import hypernetwork.model.AS;
import hypernetwork.model.ArrayAux;
import hypernetwork.model.GlobalData;
import hypernetwork.model.Organism;
import hypernetwork.sim.SimFunc04;

import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ForkJoinPool;
import java.util.stream.IntStream;

/**
 * Parallel version of {@link HyperTrainGA}: the same genetic algorithm, with the
 * organisms of each generation evaluated at the same time on several threads.
 *
 * <p>Evaluating an organism (simulating it on every input vector) is almost all of
 * the work, and evaluations are independent of each other, so they run in a
 * {@link ForkJoinPool} with one worker per core. Each worker has its own copy of the
 * organism, auxiliary array, output vectors and global data, so nothing is shared
 * while simulating. The fitness cache is looked up before and filled after the
 * parallel step, on the main thread, and duplicates in a generation are simulated once.
 *
 * <p>By default selection, crossover and mutation stay on the main thread with the
 * main random generator. They take a tiny share of the time, and keeping them there
 * makes the run <b>identical to HyperTrainGA</b> with the same seeds, whatever the
 * number of threads. With {@code -Dga.parallelBreeding=true} they also run in
 * parallel: each child gets its own random generator, seeded from the main one, so a
 * run is still repeatable and does not depend on the number of threads, but it is a
 * different run from HyperTrainGA's.
 *
 * <p>Usage: the same as HyperTrainGA. {@code -Dga.threads=N} sets the number of threads
 * (default: the number of cores).
 */
public class HyperTrainGAParallel extends HyperTrainGA {

    static final int THREADS = (int) dbl("threads", Runtime.getRuntime().availableProcessors());
    static final boolean PARALLEL_BREEDING = Boolean.getBoolean("ga.parallelBreeding");

    private ForkJoinPool pool;
    private ThreadLocal<Worker> workers;

    public static void main(String[] args) {
        new HyperTrainGAParallel().run(args);
    }

    /** What one thread needs to simulate or mutate an organism without touching anyone else's data. */
    private final class Worker {
        final Organism org = new Organism();
        final ArrayAux[] aux = new ArrayAux[gd.totalNumberOfMolecules + 1];
        final AS[] out = new AS[gd.nInputV + 1];
        final GlobalData g = gd.copy();
        final long[] times = new long[3];

        Worker() {
            SimFunc04.createCopyOrganism(org, scratch);
        }

        double evaluate(Genome genome) {
            toOrganism(genome, org);
            SimFunc04.fillRelationArray(org, g, aux);
            SimFunc04.setMoleculesInitial(org, aux);
            SimFunc04.setCountersInitial(org);
            return SimFunc04.epochPop(org, g, inputV, out, desiredV, rnd, aux, Constants.TRAIN);
        }
    }

    private final List<Worker> allWorkers = new ArrayList<>();

    @Override
    void setup() {
        pool = new ForkJoinPool(Math.max(1, THREADS));
        workers = ThreadLocal.withInitial(() -> {
            Worker w = new Worker();
            synchronized (allWorkers) {
                allWorkers.add(w);
            }
            return w;
        });
    }

    @Override
    void finish() {
        if (pool != null) pool.shutdown();
    }

    @Override
    void collectTimes() {
        // Selection, crossover and mutation time measured inside the workers (CPU time added over threads)
        synchronized (allWorkers) {
            for (Worker w : allWorkers) {
                tSelection += w.times[0];
                tCrossover += w.times[1];
                tMutation += w.times[2];
                w.times[0] = w.times[1] = w.times[2] = 0;
            }
        }
    }

    @Override
    void evaluateAll(List<Genome> gs) {
        long t0 = System.nanoTime();
        // 1. Cache lookups and duplicates, on the main thread
        Map<String, List<Genome>> pending = new LinkedHashMap<>();
        for (Genome x : gs) {
            if (!Double.isNaN(x.fitness)) continue;
            Double known = cache.get(x.key());
            if (known != null) {
                x.fitness = known;
            } else {
                pending.computeIfAbsent(x.key(), k -> new ArrayList<>()).add(x);
            }
        }
        if (!pending.isEmpty()) {
            List<List<Genome>> groups = new ArrayList<>(pending.values());
            double[] fit = new double[groups.size()];
            // 2. Simulations in parallel, one task per distinct organism
            if (groups.size() == 1) {
                fit[0] = workers.get().evaluate(groups.get(0).get(0));
            } else {
                pool.submit(() -> IntStream.range(0, groups.size()).parallel()
                        .forEach(k -> fit[k] = workers.get().evaluate(groups.get(k).get(0)))).join();
            }
            // 3. Results back into the population and the cache, in order
            for (int k = 0; k < groups.size(); k++) {
                for (Genome x : groups.get(k)) x.fitness = fit[k];
                cache.put(groups.get(k).get(0).key(), fit[k]);
            }
            evaluations += groups.size();
        }
        tEvaluation += System.nanoTime() - t0;
    }

    @Override
    List<Genome> breed(List<Genome> pop, int count, int epoch) {
        if (!PARALLEL_BREEDING) return super.breed(pop, count, epoch);
        for (Genome g : pop) g.key(); // computed here so the threads only read it
        // Seeds drawn in order on the main thread, so the run does not depend on the threads
        long[][] seeds = new long[count][2];
        for (int n = 0; n < count; n++) {
            seeds[n][0] = rnd.next(1, 2147483562L);
            seeds[n][1] = rnd.next(1, 2147483398L);
        }
        Genome[] kids = new Genome[count];
        long t0 = System.nanoTime();
        pool.submit(() -> IntStream.range(0, count).parallel().forEach(n -> {
            Worker w = workers.get();
            kids[n] = makeChild(pop, epoch, new CRan32(seeds[n][0], seeds[n][1]), w.org, w.times);
        })).join();
        List<Genome> out = new ArrayList<>(count);
        for (Genome k : kids) out.add(k);
        return out;
    }
}
