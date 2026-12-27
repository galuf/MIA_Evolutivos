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

/**
 * Port of hypertrain2.cc: hill climbing with a single organism.
 * Each epoch mutates the current best, evaluates it and keeps it when its
 * performance is equal or better.
 *
 * Usage: parameter_file input_file #epochs result_file [1 = display learning, 2 = plot organism]
 */
public class HyperTrain2 {
    public static void main(String[] args) {
        new HyperTrain2().run(args);
    }

    /** Hook used by HyperTrain22 to add its adaptive mutation; returns nothing here. */
    protected boolean adaptive() {
        return false;
    }

    public void run(String[] args) {
        long initime = System.currentTimeMillis() / 1000L;
        String mytime1 = CFormat.asctime();

        final int maxcolsaveres = 10;
        Organism org = new Organism();
        Organism orgBest = new Organism();
        Organism org1 = new Organism();
        int terminaC = 0;
        int i, ii, ll, cc;
        GlobalData gd = new GlobalData();

        CRan32 rnd = new CRan32(initime, (System.currentTimeMillis() / 1000L) + 999);
        if ((args.length < 4) || (args.length > 5))
            Errors.error("Input: parameter_file input_file #epochs result_file [Optional plotting: 1 =display learning, 2 =Plot organism]");

        gd.actualIter = 1;
        gd.nIter = Integer.parseInt(args[2]);
        if (gd.nIter <= 0) Errors.error("Number of iterations should be > 0");

        FileMag04.readParametersFile(args[0], org, gd, rnd);
        ArrayAux[] aOrg = new ArrayAux[gd.totalNumberOfMolecules + 1];

        if (adaptive()) {
            // hypertrain22 reads the parameters a second time into an extra organism.
            // It is never used for training, but reading it resets the random generator
            // and preparing it draws random numbers, so it changes the whole run.
            FileMag04.readParametersFile(args[0], org1, gd, rnd);
        }

        final short lengthResultArray = 100;
        double[][] saveres = new double[lengthResultArray][maxcolsaveres];

        cc = Programs.readFirstInt(args[1]);
        if (cc <= 0) Errors.error("Number of input vectors should be greather than zero ");
        gd.nInputV = cc;

        try (BufferedWriter fileResults = Files.newBufferedWriter(Path.of(args[3]), StandardCharsets.UTF_8)) {
            gd.lookat = 0;
            if (args.length == 5) gd.lookat = Integer.parseInt(args[4]);
            if ((gd.lookat > 2) || (gd.lookat < 0)) Errors.error("Optional plotting parameter should be 0, 1 or 2.");

            AS[] inputV = new AS[cc + 1];
            AS[] desiredV = new AS[cc + 1];
            FileMag04.readInputFile(args[1], inputV, desiredV, gd);
            AS[] outputV = new AS[gd.nInputV + 1];
            gd.gError = 0.0;
            gd.gErrorStep = 0.0;
            gd.cTime = 0;
            gd.nTry = 1;

            SimFunc04.warmingUpRandom(rnd);
            SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, org, gd);
            SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, org, gd);
            SimFunc04.setReadoutMoleculesRandom(org, rnd);
            SimFunc04.setInhibitorMolecules(org, gd, rnd);

            if (adaptive()) {
                SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, org1, gd);
                SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, org1, gd);
                SimFunc04.setReadoutMoleculesRandom(org1, rnd);
                SimFunc04.setInhibitorMolecules(org1, gd, rnd);
                System.out.println(org.ocells[1].mols[1].rActivation);
                System.out.println(org1.ocells[1].mols[1].rActivation);
            }

            SimFunc04.createCopyOrganism(orgBest, org);
            gd.gErrorStep = gd.gError;

            if (gd.lookat == 2) System.out.println("Press Ctrl-Break to end the simulation or Continue. ");

            i = gd.actualIter;
            ii = 0;
            if (gd.lookat == 1)
                System.out.println("# Epoch \t Current \t Best  \t No. Molecules mutated ");

            int estancamiento = 0;
            double mutacionInicial = gd.mutationRateMolCell;

            while ((i <= gd.nIter) && (terminaC == 0)) {
                gd.actualIter = i;
                SimFunc04.setCountersInitial(orgBest);
                gd.gErrorStep = SimFunc04.epoch(orgBest, gd, inputV, outputV, desiredV, rnd, aOrg, Constants.TRAIN);
                if (gd.lookat == 1)
                    System.out.println(i + "\t" + CFormat.g(gd.gErrorStep) + "\t" + CFormat.g(gd.gError) + "\t" + gd.counterMutatedMolecules);

                if (gd.gErrorStep >= gd.gError) {
                    if (gd.gErrorStep > gd.gError) estancamiento = 0;
                    gd.gError = gd.gErrorStep;
                    SimFunc04.justCopyOrganism(org, orgBest);
                    FileMag04.saveOrganismFile(args, org, gd);
                } else {
                    SimFunc04.justCopyOrganism(orgBest, org);
                    estancamiento++;
                }

                if (adaptive()) {
                    if (estancamiento == 1500) {
                        if (gd.mutationRateMolCell <= 100 && gd.gError < 0.9) {
                            gd.mutationRateMolCell += (1 - gd.gError);
                            estancamiento = 0;
                        } else if (gd.gError >= 0.9 && gd.mutationRateMolCell > 0) {
                            gd.mutationRateMolCell -= 5 * (1 - gd.gError);
                        }
                    }
                    System.out.println("Estancamiento : " + estancamiento);
                }

                saveres[ii][0] = i;
                saveres[ii][1] = gd.gErrorStep;
                saveres[ii][2] = gd.gError;
                saveres[ii][3] = gd.mutationRateMolCell;
                saveres[ii][4] = gd.thresholdActivation;
                saveres[ii][5] = gd.counterMutatedMolecules;
                i++;
                ii++;

                if (ii >= lengthResultArray) {
                    for (ll = 0; ll < ii; ll++) writeRow(fileResults, saveres[ll]);
                    ii = 0;
                }

                if ((1.0 - gd.gError) < gd.minimalGlobalError) {
                    System.err.println(" OK! ");
                    terminaC = Constants.TRUE;
                }
            }
            FileMag04.saveOrganismFile(args, org, gd);
            for (ll = 0; ll < ii; ll++) writeRow(fileResults, saveres[ll]);

            long fintime = System.currentTimeMillis() / 1000L;
            String mytime2 = CFormat.asctime();
            int ntime = (int) (fintime - initime);
            int nhour = ntime / 3600;
            ntime = ntime % 3600;
            int nmin = ntime / 60;
            int nsec = ntime % 60;
            fileResults.write("## Seeds    : " + gd.seed1 + ", " + gd.seed2); fileResults.newLine();
            fileResults.write("## Runtime  : " + nhour + "h " + nmin + "m " + nsec + "s."); fileResults.newLine();
            fileResults.write("## Begins at: " + mytime1); fileResults.newLine();
            fileResults.write("## Ends   at: " + mytime2); fileResults.newLine();
            if (gd.lookat == 1) {
                System.out.println("## Runtime  : " + nhour + "h " + nmin + "m " + nsec + "s.");
                if (adaptive()) {
                    System.out.println("Matucaion Inicial : " + CFormat.g(mutacionInicial));
                    System.out.println("Matacion Final : " + CFormat.g(gd.mutationRateMolCell));
                }
            }
        } catch (IOException e) {
            Errors.error("Error opening results file");
        }
    }

    private static void writeRow(BufferedWriter out, double[] r) throws IOException {
        out.write(CFormat.g(r[0]) + "\t" + CFormat.g(r[1]) + "\t" + CFormat.g(r[2]) + "\t"
                + CFormat.g(r[3]) + "\t" + CFormat.g(r[4]) + "\t" + CFormat.g(r[5]));
        out.newLine();
    }
}
