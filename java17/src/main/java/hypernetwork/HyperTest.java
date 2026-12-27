package hypernetwork;

import hypernetwork.io.FileMag04;
import hypernetwork.model.AS;
import hypernetwork.model.ArrayAux;
import hypernetwork.model.GlobalData;
import hypernetwork.model.Organism;
import hypernetwork.sim.SimFunc04;
import hypernetwork.util.CFormat;
import hypernetwork.util.Errors;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

/**
 * Port of hypertest.cc: loads the organism saved by a trainer
 * (parameter_file + "-organism.txt"), runs every vector of the data file
 * and prints the performance and the table of hits.
 *
 * Usage: parameter_file input_file plotting [1 = display, 2 = plot organism into plotorg/]
 */
public class HyperTest {
    public static void main(String[] args) {
        new HyperTest().run(args);
    }

    public void run(String[] args) {
        Organism org = new Organism();
        GlobalData gd = new GlobalData();
        long now = System.currentTimeMillis() / 1000L;
        CRan32 rnd = new CRan32(now, now + 999);
        if (args.length != 3) Errors.error("Needed for testing: parameter_file input_file plotting[1=display learning, 2 =Plot organism]");

        gd.actualIter = 1;
        FileMag04.readParametersFile(args[0], org, gd, rnd);
        ArrayAux[] aOrg = new ArrayAux[gd.totalNumberOfMolecules + 1];

        int cc = Programs.readFirstInt(args[1]);
        if (cc <= 0) Errors.error("Number of input vectors should be greather than zero ");
        gd.nInputV = cc;
        AS[] inputV = new AS[cc + 1];
        AS[] desiredV = new AS[cc + 1];
        FileMag04.readInputFile(args[1], inputV, desiredV, gd);

        // As in the C++ version, the plotting argument is also stored as the epoch number.
        gd.actualIter = Integer.parseInt(args[2]);
        AS[] outputV = new AS[gd.nInputV + 1];
        int plot = Integer.parseInt(args[2]);

        gd.lookat = 1;
        if (plot == 2) {
            gd.lookat = 2;
            try {
                Files.createDirectories(Path.of("plotorg"));
            } catch (IOException e) {
                Errors.error("Cannot create the plotorg directory");
            }
        }

        gd.gError = 0.0;
        gd.gErrorStep = 0.0;
        System.out.println("\t\tHypernetwork testing function");
        System.out.println();
        int counterfound = FileMag04.readOrganismFile(args, org, gd);
        if (counterfound > 0) {
            SimFunc04.fillRelationArray(org, gd, aOrg);
            SimFunc04.setMoleculesInitial(org, aOrg);
            gd.cTime = 1;
            if (plot == 2) System.out.println("Press Ctrl-Break to end the simulation or Continue. ");
            for (int j = 1; j <= gd.nInputV; j++) {
                if (plot == 2)
                    System.out.println("Input vector No." + j + ": " + SimFunc04.asString(inputV[j], gd.inputStringLength)
                            + ", Desired Output: " + SimFunc04.asString(desiredV[j], gd.outputStringLength));
                gd.initialTimeVector = gd.cTime;
                gd.currentInputVector = j;
                SimFunc04.activateInputCellsStatesWithN(inputV, j, org, gd, gd.fractionInputVector, aOrg);
                SimFunc04.spreadInfluencesOrganism(org, gd, aOrg);
                SimFunc04.getOutputVectorOrMode(outputV, j, org, gd);
                if (plot == 2) {
                    System.out.println(" Hypernetwork output: " + SimFunc04.asString(outputV[j], gd.outputStringLength));
                    FileMag04.plotOrgPpm(org, gd.cTime, aOrg);
                }
                gd.cTime++;
                SimFunc04.setMoleculesInitial(org, aOrg);
            }
            gd.gError = SimFunc04.evaluateGlobalError(inputV, desiredV, outputV, gd.nInputV, gd.outputStringLength, gd);
            System.out.println("Training performance evaluated: " + CFormat.g(gd.gError));
            gd.gError = SimFunc04.evaluateGlobalErrorTesting(inputV, desiredV, outputV, gd.nInputV, gd.outputStringLength, gd);
            System.out.println("Accuracy (#correct entries / #total entries): " + CFormat.g(gd.gError));
        }
        System.out.println();
        System.out.println("Author: Jose L. Segovia-Juarez, (c) 2001/4.");
        System.out.println();
    }
}
