package hypernetwork.io;

import hypernetwork.CRan32;
import hypernetwork.Constants;
import hypernetwork.model.AS;
import hypernetwork.model.Cell;
import hypernetwork.model.GlobalData;
import hypernetwork.model.Molecule;
import hypernetwork.model.Organism;
import hypernetwork.util.Errors;
import hypernetwork.util.RandUtil;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

public final class FileMag04 {
    private FileMag04() {}

    public static void readParametersFile(String filePath, Organism org, GlobalData gdata, CRan32 rnd) {
        TokenReader reader = new TokenReader(filePath);

        String name;
        int d1, d2, d3, ncell, x, y, nreadout;
        float fd1;
        long rd1 = 1;
        long rd2 = 2;
        float muta1 = 0.0f;
        float muta2 = 0.0f;
        gdata.mutationRateMolCell = 1;
        gdata.mutationRateAtomMol = 1;
        nreadout = 2;

        while ((name = reader.next()) != null) {
            if (name.equals("molecular_shape_size")) {
                d1 = reader.nextInt("molecular_shape_size");
                gdata.shapeSize = d1;
                continue;
            }
            if (name.equals("create_organism")) {
                d1 = reader.nextInt("create_organism");
                gdata.numberOfCells = d1;
                org.ncells = d1;
                if (d1 > Constants.MAX_N_CELL_ORG) Errors.error(" Excesive number of cells !");
                if (d1 <= 0) Errors.error("Number of cells should be > 0");
                org.ocells = new Cell[d1 + 1];
                continue;
            }
            if (name.equals("create_cell")) {
                ncell = reader.nextInt("create_cell:ncell");
                d1 = reader.nextInt("create_cell:total_molecules");
                String topol = reader.next("create_cell:topology");
                x = reader.nextInt("create_cell:x");
                y = reader.nextInt("create_cell:y");
                String type = reader.next("create_cell:type");
                nreadout = reader.nextInt("create_cell:readout");

                if ((x <= 0) || (y <= 0) || (ncell <= 0) || (d1 <= 0))
                    Errors.error(" Expecting a number, wrong topology, or number of molecules to create the cell ", ncell);
                if (d1 != (x * y)) Errors.error("Wrong topology, Number of molecules !=  X * Y in cell", ncell);
                if (nreadout < 0) Errors.error("Incorrect number of readouts for cell. Readouts should be > 0 in cell ", ncell);

                Cell newCell = new Cell();
                newCell.mols = new Molecule[d1 + 1];
                for (int idx = 1; idx <= d1; idx++) {
                    newCell.mols[idx] = new Molecule();
                }
                newCell.cellId = ncell;
                newCell.cellNMolec = d1;
                newCell.x = x;
                newCell.y = y;
                newCell.cellNReadout = nreadout;
                if (topol.equals("rect")) newCell.topology = Constants.TOPOLOGY_RECTANGLE;
                else Errors.error("Wrong cell topology at create cell ", ncell);

                if (type.equals("input")) newCell.cellType = Constants.INPUT;
                else if (type.equals("input_output")) newCell.cellType = Constants.INPUT_OUTPUT;
                else if (type.equals("internal1")) newCell.cellType = Constants.METAB1;
                else if (type.equals("internal2")) newCell.cellType = Constants.METAB2;
                else if (type.equals("output")) newCell.cellType = Constants.OUTPUT;
                else Errors.error("Wrong cell type at cell ", ncell);

                org.ocells[ncell] = newCell;
                continue;
            }

            if (name.equals("n_receptors_cell")) {
                d1 = reader.nextInt("n_receptors_cell:cell");
                d2 = reader.nextInt("n_receptors_cell:value");
                if (d2 <= 0) Errors.error("Number of receptors should be > 0 at cell ", d1);
                org.ocells[d1].cellNRMol = d2;
                continue;
            }
            if (name.equals("n_effectors_cell")) {
                d1 = reader.nextInt("n_effectors_cell:cell");
                d2 = reader.nextInt("n_effectors_cell:value");
                if (d2 <= 0) Errors.error("Number of effectors should be > 0 in cell ", d1);
                org.ocells[d1].cellNEMol = d2;
                continue;
            }
            if (name.equals("n_internal_cell")) {
                d1 = reader.nextInt("n_internal_cell:cell");
                d2 = reader.nextInt("n_internal_cell:value");
                if (d2 <= 0) Errors.error("Number of internal molecules should be > 0 in cell ", d1);
                org.ocells[d1].cellNIMol = d2;
                continue;
            }
            if (name.equals("p_inhibitors_cell")) {
                d1 = reader.nextInt("p_inhibitors_cell:cell");
                d2 = reader.nextInt("p_inhibitors_cell:value");
                if (d1 <= 0) Errors.error("Number of cell should be > 0 ");
                if (d2 < 0) Errors.error("p_inhibitors parameters should be >= 0 ");
                org.ocells[d1].pInhibitors = d2;
                continue;
            }
            if (name.equals("copy_structure_cell")) {
                d1 = reader.nextInt("copy_structure_cell:source");
                d2 = reader.nextInt("copy_structure_cell:dest");
                if ((d1 <= 0) || (d2 <= 0)) Errors.error("copy: number of cell error ");
                if (org.ocells[d1].cellNMolec != org.ocells[d2].cellNMolec)
                    Errors.error("copy_structure_cell not possible, number of molecules of cells are different -cell No.", d2);
                if (org.ocells[d1].x != org.ocells[d2].x)
                    Errors.error("copy_structure_cell not possible, topology on x are different -cell No.", d2);
                if (org.ocells[d1].y != org.ocells[d2].y)
                    Errors.error("copy_structure_cell not possible, topology on y are different -cell No.", d2);
                org.ocells[d2].cellNIMol = org.ocells[d1].cellNIMol;
                org.ocells[d2].cellNRMol = org.ocells[d1].cellNRMol;
                org.ocells[d2].cellNEMol = org.ocells[d1].cellNEMol;
                org.ocells[d2].pInhibitors = org.ocells[d1].pInhibitors;
                org.ocells[d2].cellNReadout = org.ocells[d1].cellNReadout;
                continue;
            }
            if (name.equals("copy_structure_cell_range")) {
                d1 = reader.nextInt("copy_structure_cell_range:source");
                d2 = reader.nextInt("copy_structure_cell_range:start");
                d3 = reader.nextInt("copy_structure_cell_range:end");
                if ((d1 <= 0) || (d2 <= 0) || (d3 <= 3)) Errors.error("copy_range: number of cell error at ", d2);
                for (int k = d2; k <= d3; k++) {
                    if (org.ocells[k].cellNMolec != org.ocells[d1].cellNMolec)
                        Errors.error("copy_structure_cell not possible, number of molecules of cells are different -cell No. ", k);
                    if (org.ocells[k].x != org.ocells[d1].x)
                        Errors.error("copy_structure_cell not possible, topology on x are different -cell No.", d2);
                    if (org.ocells[k].y != org.ocells[d1].y)
                        Errors.error("copy_structure_cell not possible, topology on y are different -cell No.", d2);
                    org.ocells[k].cellNIMol = org.ocells[d1].cellNIMol;
                    org.ocells[k].cellNRMol = org.ocells[d1].cellNRMol;
                    org.ocells[k].cellNEMol = org.ocells[d1].cellNEMol;
                    org.ocells[k].pInhibitors = org.ocells[d1].pInhibitors;
                    org.ocells[k].cellNReadout = org.ocells[d1].cellNReadout;
                    org.ocells[k].readout = new ArrayList<>(org.ocells[d1].readout);
                }
                continue;
            }
            if (name.equals("cell_cell")) {
                d1 = reader.nextInt("cell_cell:cell");
                d2 = reader.nextInt("cell_cell:dest");
                if ((d1 <= 0) || (d2 <= 0)) Errors.error("cell_cell: number of cell error at", d1);
                if (d1 > org.ncells) Errors.error("Cell not found, cell_cell command at cell ", d1);
                if (d2 > org.ncells) Errors.error("Cell not found, cell_cell command at cell ", d1);
                org.ocells[d1].interactionCell.add((long) d2);
                continue;
            }
            if (name.equals("cell_cell_copydest_range")) {
                ncell = reader.nextInt("cell_cell_copydest_range:cell");
                d1 = reader.nextInt("cell_cell_copydest_range:start");
                d2 = reader.nextInt("cell_cell_copydest_range:end");
                if ((ncell <= 0) || (d1 <= 0) || (d2 <= 0)) Errors.error("copy cell_cell range error");
                if (d1 > org.ncells) Errors.error("Cell not found, cell_cell command at cell ", ncell);
                if (d2 > org.ncells) Errors.error("Cell not found, cell_cell command at cell ", ncell);
                for (int jjj = d1; jjj <= d2; jjj++) {
                    org.ocells[ncell].interactionCell.add((long) jjj);
                }
                continue;
            }
            if (name.equals("fraction_input_vector")) {
                d1 = reader.nextInt("fraction_input_vector");
                if (d1 <= 0) Errors.error("fraction input should be > 0");
                gdata.fractionInputVector = d1;
                continue;
            }
            if (name.equals("threshold_activation")) {
                d1 = reader.nextInt("threshold_activation");
                if (d1 == 0) Errors.warning("Threshold activation == 0");
                if (d1 < 0) Errors.error("threshold activation should be >= 0");
                gdata.thresholdActivation = d1;
                continue;
            }
            if (name.equals("threshold_inhibition")) {
                d1 = reader.nextInt("threshold_inhibition");
                if (d1 == 0) Errors.warning("Threshold inhibiton == 0");
                if (d1 < 0) Errors.error("threshold inhibition should be >= 0");
                gdata.thresholdInhibition = d1;
                continue;
            }
            if (name.equals("minimal_global_error")) {
                fd1 = reader.nextFloat("minimal_global_error");
                if (fd1 <= 0) Errors.error("minimal error should be > 0");
                gdata.minimalGlobalError = fd1;
                continue;
            }
            if (name.equals("seeds")) {
                String mytime = reader.next("seeds");
                if (mytime.equalsIgnoreCase("CLOCK")) {
                    rd1 = (System.currentTimeMillis() / 1000L) - 96330000L;
                    String nextSeed = reader.next("seeds2");
                    if (nextSeed.equalsIgnoreCase("CLOCK")) {
                        rd2 = rd1 + 9133;
                        rnd.reset(rd1, rd2);
                        rd2 = rnd.next(1, 99999);
                    } else {
                        rd2 = Long.parseLong(nextSeed);
                    }
                    if (rd2 <= 0) rd2 = rd1 + 9133;
                    rnd.reset(rd1, rd2);
                } else {
                    rd1 = Long.parseLong(mytime);
                    String nextSeed = reader.next("seeds2");
                    if (nextSeed.equalsIgnoreCase("CLOCK")) {
                        rd2 = (System.currentTimeMillis() / 1000L) - 963300000L;
                    } else {
                        rd2 = Long.parseLong(nextSeed);
                    }
                    if (rd2 <= 0) rd2 = rd1 + 9133;
                    rnd.reset(rd1, rd2);
                }
                gdata.seed1 = rd1;
                gdata.seed2 = rd2;
                continue;
            }
            if (name.equals("mutation_rate_mol_cell")) {
                muta1 = reader.nextFloat("mutation_rate_mol_cell");
                if ((muta1 <= 0) || (muta1 > 100))
                    Errors.error(" mutation_rate_mol_cel should should be between 1 - 100.");
                gdata.mutationRateMolCell = muta1;
                continue;
            }
            if (name.equals("mutation_rate_atom_mol")) {
                muta2 = reader.nextFloat("mutation_rate_atom_mol");
                if ((muta2 <= 0) || (muta2 > 100))
                    Errors.error(" mutation_rate_atom_mol should be 1 - 100.");
                gdata.mutationRateAtomMol = muta2;
                continue;
            }
            if (name.equals("end.") || name.equals("end")) {
                break;
            }
            if (name.equals("//") || name.startsWith("//")) {
                reader.skipLine();
                continue;
            }
            Errors.error("Incorrect token in parameter file. Token unknown: ", name);
        }

        // assign location for the cells
        int row1 = 0, row2 = 0, row3 = 0, row4 = 0;
        for (int i = 1; i <= gdata.numberOfCells; i++) {
            org.ocells[i].thresholdActivation = gdata.thresholdActivation;
            org.ocells[i].thresholdInhibition = gdata.thresholdInhibition;
            org.ocells[i].locX = org.ocells[i].cellType;
            if ((org.ocells[i].cellType == Constants.INPUT) || (org.ocells[i].cellType == Constants.INPUT_OUTPUT)) {
                row1++;
                org.ocells[i].locY = row1;
            } else if (org.ocells[i].cellType == Constants.METAB1) {
                row2++;
                org.ocells[i].locY = row2;
            } else if (org.ocells[i].cellType == Constants.METAB2) {
                row3++;
                org.ocells[i].locY = row3;
            } else if (org.ocells[i].cellType == Constants.OUTPUT) {
                row4++;
                org.ocells[i].locY = row4;
            } else {
                Errors.error("Incorrect organism layout. Please check the number of cells and declarations.");
            }
        }

        // filling molecular data
        int nOfMol;
        gdata.totalNumberOfMolecules = 0;
        for (int i = 1; i <= gdata.numberOfCells; i++) {
            int cx = 1;
            int cy = 1;
            int rows = org.ocells[i].x;
            int cols = org.ocells[i].y;
            nOfMol = org.ocells[i].cellNMolec;
            gdata.totalNumberOfMolecules += nOfMol;
            org.ocells[i].isActive = 0;
            if ((org.ocells[i].cellNRMol + org.ocells[i].cellNEMol + org.ocells[i].cellNIMol) != org.ocells[i].cellNMolec)
                Errors.error("Incorrect number of receptor, effector, or internal molecules at cell ", i);

            for (int j = 1; j <= org.ocells[i].cellNMolec; j++) {
                Molecule mol = org.ocells[i].mols[j];
                mol.locX = cx;
                mol.locY = cy;
                if (cy >= cols) {
                    cy = 0;
                    cx++;
                }
                cy++;
                mol.molId = j;
                mol.molShape = RandUtil.randString(gdata.shapeSize, rnd);
                mol.rActivation = RandUtil.randString(gdata.shapeSize, rnd);
                mol.rInhibition = RandUtil.randString(gdata.shapeSize, rnd);
                mol.flagInhi = Constants.FALSE;
                mol.molState[0] = Constants.READY;
                mol.molState[1] = Constants.NULLSTATE;
                mol.molType = Constants.INTERN;
                mol.molWasActivated = 0;
            }

            // assign randomly the receptor and effector molecules
            int j = 1;
            int mmolec;
            do {
                mmolec = (int) rnd.next(1, org.ocells[i].cellNMolec);
                if (org.ocells[i].mols[mmolec].molType == Constants.INTERN) {
                    org.ocells[i].mols[mmolec].molType = Constants.RECEPTOR;
                    j++;
                }
            } while (j <= org.ocells[i].cellNRMol);

            j = 1;
            do {
                mmolec = (int) rnd.next(1, org.ocells[i].cellNMolec);
                if (org.ocells[i].mols[mmolec].molType == Constants.INTERN) {
                    org.ocells[i].mols[mmolec].molType = Constants.EFFECTOR;
                    j++;
                }
            } while (j <= org.ocells[i].cellNEMol);
        }
    }

    public static void readInputFile(String filePath, AS[] inputV, AS[] desiredV, GlobalData gdata) {
        TokenReader reader = new TokenReader(filePath);
        int cc = reader.nextInt("input_vectors_count");
        if (cc <= 0) Errors.error("Number of input vectors should be greather than zero ");
        gdata.nInputV = cc;
        gdata.inputStringLength = reader.nextInt("input_string_length");
        gdata.outputStringLength = reader.nextInt("output_string_length");
        if (gdata.inputStringLength > Constants.MAX_INPUT_SHAPE_SIZE)
            Errors.error("Increase -max_input_shape_size- value ");
        if (gdata.outputStringLength > Constants.MAX_INPUT_SHAPE_SIZE)
            Errors.error("Increase -max_input_shape_size- value ");

        int i = 1;
        while (true) {
            String in = reader.next();
            if (in == null) break;
            String out = reader.next("desired_output");
            if (i >= inputV.length || i >= desiredV.length) break;
            inputV[i] = new AS();
            desiredV[i] = new AS();
            copyToCharArray(in, inputV[i].data);
            copyToCharArray(out, desiredV[i].data);

            for (int k = 0; k < gdata.inputStringLength; k++) {
                char c = inputV[i].data[k];
                if (c != '0' && c != '1' && c != 'X')
                    Errors.error("Incorrect character [allowed only '0','1', or 'X'] in input data at line ", i);
            }
            for (int k = 0; k < gdata.outputStringLength; k++) {
                char c = desiredV[i].data[k];
                if (c != '0' && c != '1')
                    Errors.error("Incorrect character [allowed only '0','1'] in desired output at line ", i);
            }

            i++;
            if (i > cc) break;
        }
        i--;
        if (i != cc) {
            Errors.error("Incorrect number of input vectors, current count is ", i);
        }
    }

    public static void saveOrganismFile(String[] argv, Organism org, GlobalData gd) {
        String fileName = argv[0] + "-organism.txt";
        try (BufferedWriter writer = new BufferedWriter(new OutputStreamWriter(Files.newOutputStream(Path.of(fileName)), StandardCharsets.UTF_8))) {
            writer.write(Integer.toString(gd.actualIter));
            writer.newLine();
            writer.write(hypernetwork.util.CFormat.g(gd.gError));
            writer.newLine();
            for (int i = 1; i <= org.ncells; i++) {
                for (int j = 1; j <= org.ocells[i].cellNMolec; j++) {
                    Molecule mol = org.ocells[i].mols[j];
                    writer.write(i + "\t" + j + "\t" + mol.molType + "\t" + mol.locX + "\t" + mol.locY + "\t");
                    writer.write(nullToEmpty(mol.molShape) + "\t");
                    writer.write(nullToEmpty(mol.rActivation) + "\t");
                    writer.write(nullToEmpty(mol.rInhibition) + "\t");
                    writer.write(mol.molInReadout + "\t" + mol.flagInhi);
                    writer.newLine();
                }
            }
        } catch (IOException e) {
            Errors.error("Organism file cannot be created! " + e.getMessage());
        }
    }

    public static int readOrganismFile(String[] argv, Organism org, GlobalData gd) {
        String fileName = argv[0] + "-organism.txt";
        TokenReader reader = new TokenReader(fileName);
        int epoch = reader.nextInt("epoch");
        double readerror = Double.parseDouble(reader.next("error"));
        System.out.println("Reading organism data at epoch: " + epoch);
        System.out.println("Training performance registered at file: " + hypernetwork.util.CFormat.g(readerror));

        while (true) {
            String token = reader.next();
            if (token == null) break;
            int i = Integer.parseInt(token);
            int j = reader.nextInt("mol");
            Molecule mol = org.ocells[i].mols[j];
            mol.molType = reader.nextInt("mol_type");
            mol.locX = reader.nextInt("loc_x");
            mol.locY = reader.nextInt("loc_y");
            mol.molShape = reader.next("mol_shape");
            mol.rActivation = reader.next("r_activation");
            mol.rInhibition = reader.next("r_inhibition");
            mol.molInReadout = reader.nextInt("mol_in_readout");
            mol.flagInhi = reader.nextInt("flag_inhi");
        }
        return epoch;
    }

    public static void readTestFile(String filePath, AS[] testV, int[] testStringLength, int[] count) {
        TokenReader reader = new TokenReader(filePath);
        int cc = reader.nextInt("test_vectors_count");
        count[0] = cc;
        testStringLength[0] = reader.nextInt("test_string_length");
        int i = 1;
        while (true) {
            String value = reader.next();
            if (value == null) break;
            if (i >= testV.length) break;
            testV[i] = new AS();
            copyToCharArray(value, testV[i].data);
            i++;
            if (i > cc) break;
        }
        i--;
        if (i != cc) {
            Errors.error("Incorrect number of test vectors, current count is ", i);
        }
    }

    public static void savingResultsMolStep(Organism org, GlobalData gd, int state) {
        long intId = gd.cTime;
        String fileName = "tmplot/organism-r" + intId;
        try {
            Files.createDirectories(Path.of("tmplot"));
        } catch (IOException e) {
            Errors.error("Result file not found! " + e.getMessage());
        }
        try (BufferedWriter writer = new BufferedWriter(new OutputStreamWriter(Files.newOutputStream(Path.of(fileName)), StandardCharsets.UTF_8))) {
            for (int i = 1; i <= org.ncells; i++) {
                int maxRow = org.ocells[i].x;
                for (int j = 1; j <= org.ocells[i].cellNMolec; j++) {
                    writer.write(org.ocells[i].mols[j].locX + "\t" + org.ocells[i].mols[j].locY + "\t");
                    writer.write(Integer.toString(org.ocells[i].mols[j].molState[state]));
                    writer.newLine();
                    if ((j % maxRow) == 0) writer.newLine();
                }
                writer.newLine();
            }
            writer.newLine();
        } catch (IOException e) {
            Errors.error("Result file not found! " + e.getMessage());
        }
    }

    public static void readGlobalFile(String[] argv, GlobalData gdata) {
        String pid = argv[2];
        String fileName = argv[0] + "-global-r" + pid;
        TokenReader reader = new TokenReader(fileName);
        while (true) {
            String name = reader.next();
            if (name == null) break;
            if (name.equals("seeds")) {
                int d1 = reader.nextInt("seed1");
                int d2 = reader.nextInt("seed2");
                gdata.seed1 = d1;
                gdata.seed2 = d2;
                if ((d1 <= 0) || (d2 <= 0)) Errors.error("seeds in global file should be positive");
                continue;
            }
            if (name.equals("iterations")) {
                int d1 = reader.nextInt("iterations");
                if (d1 <= 0) Errors.error("Iterations in global file should be positive");
                gdata.actualIter = d1;
                continue;
            }
            if (name.equals("global_error")) {
                gdata.gError = Double.parseDouble(reader.next("global_error"));
            }
        }
    }

    public static void checkFiles(String[] argv) {
        String pid = argv[2];
        String organism = argv[0] + "-organism-r" + pid;
        String global = argv[0] + "-global-r" + pid;
        if (!Files.exists(Path.of(organism))) {
            Errors.error("File do not exists ", organism);
        }
        if (!Files.exists(Path.of(global))) {
            Errors.error("File do not exists ", global);
        }
    }

    public static void plotOrgPpm(Organism org, long time, hypernetwork.model.ArrayAux[] aOrg) {
        String pid = Long.toString(time);
        String base = "plotorg/org-t" + pid;
        String fileName = base + ".pl";
        String filePs = base + ".ps";
        try {
            Files.createDirectories(Path.of("plotorg"));
        } catch (IOException e) {
            Errors.error("I cannot open .tk file. Create 'plotorg' directory.");
        }

        int molsize = 20;
        int sumColsInput = 0, sumColsInternal1 = 0, sumColsInternal2 = 0, sumColsOutput = 0;
        int sumRowsInput = 0, sumRowsInternal1 = 0, sumRowsInternal2 = 0, sumRowsOutput = 0;
        int cInput = 0, cInternal1 = 0, cInternal2 = 0, cOutput = 0;

        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            if ((org.ocells[ncell].cellType == Constants.INPUT) || (org.ocells[ncell].cellType == Constants.INPUT_OUTPUT)) {
                sumColsInput += org.ocells[ncell].x;
                cInput++;
                sumRowsInput = org.ocells[ncell].y;
            }
            if (org.ocells[ncell].cellType == Constants.METAB1) {
                sumColsInternal1 += org.ocells[ncell].x;
                cInternal1++;
                sumRowsInternal1 = org.ocells[ncell].y;
            }
            if (org.ocells[ncell].cellType == Constants.METAB2) {
                sumColsInternal2 += org.ocells[ncell].x;
                cInternal2++;
                sumRowsInternal2 = org.ocells[ncell].y;
            }
            if (org.ocells[ncell].cellType == Constants.OUTPUT) {
                sumColsOutput += org.ocells[ncell].x;
                cOutput++;
                sumRowsOutput = org.ocells[ncell].y;
            }
        }

        sumColsInput += cInput;
        sumColsInternal1 += cInternal1;
        sumColsInternal2 += cInternal2;
        sumColsOutput += cOutput;

        int maxCols = Math.max(Math.max(sumColsInput, sumColsInternal1), Math.max(sumColsInternal2, sumColsOutput));
        int maxRows = sumRowsInput + sumRowsInternal1 + sumRowsInternal2 + sumRowsOutput + 8;

        try (BufferedWriter res = new BufferedWriter(new OutputStreamWriter(Files.newOutputStream(Path.of(fileName)), StandardCharsets.UTF_8))) {
            res.write("#!/usr/bin/perl -w");
            res.newLine();
            res.write("use Tk;");
            res.newLine();
            res.write("my $padding = 10; ");
            res.newLine();
            res.write("my $height = " + (maxCols * molsize) + ";");
            res.newLine();
            res.write("my %pane    = ( width =>  10, height => $height );");
            res.newLine();
            res.write("my %canvas  = ( width => " + (maxRows * molsize) + ", height => $height); ");
            res.newLine();
            res.write("my %window  = ( width => $pane{width}+$canvas{width}+4*$padding, height => $height+2*$padding );");
            res.newLine();
            res.write("my $mw = MainWindow->new;");
            res.newLine();
            res.write("$mw->configure( -width=>$window{width}, -height=>$window{height});");
            res.newLine();
            res.write("$mw->title('Hypernetwork at clocktime =" + time + "');");
            res.newLine();
            res.write("my $pane = $mw->Frame; ");
            res.newLine();
            res.write("$pane->pack( -side=>'left', -padx=>$padding, -pady=>$padding, -fill=>'both' );");
            res.newLine();
            res.write("$pane->Button( -text=>'Continue', -command=>sub{ exit } )->pack( -side=>'top',-pady=>$padding );");
            res.newLine();
            res.write("my  $canvas = $mw->Canvas(-cursor=>'crosshair', -background=>'white',-width=>$canvas{width}, -height=>$canvas{height}); ");
            res.newLine();
            res.write("$canvas->pack (-side=>'right', -padx=>$padding, -pady=>$padding);");
            res.newLine();

            int molcounter = 1;

            if (cInternal2 == 0) {
                for (int ncell = 1; ncell <= org.ncells; ncell++) {
                    if (org.ocells[ncell].locX > Constants.METAB2) org.ocells[ncell].locX--;
                }
            }
            if (cInternal1 == 0) {
                for (int ncell = 1; ncell <= org.ncells; ncell++) {
                    if (org.ocells[ncell].locX > Constants.METAB1) org.ocells[ncell].locX--;
                }
            }
            if (cOutput == 0) {
                for (int ncell = 1; ncell <= org.ncells; ncell++) {
                    if (org.ocells[ncell].locX > Constants.INPUT) org.ocells[ncell].locX--;
                }
            }

            for (int ncell = 1; ncell <= org.ncells; ncell++) {
                int xbasecell = (org.ocells[ncell].locX - 1) * (org.ocells[ncell].x + 1) * molsize;
                int ybasecell = (org.ocells[ncell].locY - 1) * (org.ocells[ncell].y + 1) * molsize;
                for (int nmol = 1; nmol <= org.ocells[ncell].cellNMolec; nmol++) {
                    int thisState = aOrg[molcounter].currentState;
                    int mx = xbasecell + (org.ocells[ncell].mols[nmol].locX - 1) * molsize + 1;
                    int my = ybasecell + (org.ocells[ncell].mols[nmol].locY - 1) * molsize + 1;

                    if (org.ocells[ncell].mols[nmol].molInReadout > 0) {
                        res.write("$canvas->createRectangle(" + (mx - 1) + "," + (my - 1) + "," + (mx + molsize - 1) + "," + (my + molsize - 1) + ",-fill=>'green');");
                        res.newLine();
                    }

                    if (thisState == Constants.READY) {
                        res.write("$canvas->createRectangle(" + mx + "," + my + "," + (mx + molsize - 3) + "," + (my + molsize - 3) + ",-fill=>'LightYellow1');");
                        res.newLine();
                    } else if (thisState == Constants.ACTIVE) {
                        res.write("$canvas->createRectangle(" + mx + "," + my + "," + (mx + molsize - 3) + "," + (my + molsize - 3) + ",-fill=>'maroon1');");
                        res.newLine();
                    } else if (thisState == Constants.INACTIVE) {
                        res.write("$canvas->createRectangle(" + mx + "," + my + "," + (mx + molsize - 3) + "," + (my + molsize - 3) + ",-fill=>'SkyBlue1');");
                        res.newLine();
                    } else {
                        Errors.error("Incorrect state");
                    }

                    if (org.ocells[ncell].mols[nmol].molInReadout > 0) {
                        res.write("$canvas->createText(" + (mx + molsize / 2 - 1) + "," + (my + molsize / 2 - 1)
                                + ",-text=>'");
                        res.write(Integer.toString(aOrg[molcounter].tActivationsForIvector));
                        res.write("' , -font=>'-family times', -font=>'-size 14'  );");
                        res.newLine();
                    } else if (aOrg[molcounter].molType == Constants.RECEPTOR) {
                        res.write("$canvas->createText(" + (mx + molsize / 2 - 1) + "," + (my + molsize / 2 - 1)
                                + ",-text=>'r', -font=>'-family times', -font=>'-size 14');");
                        res.newLine();
                    } else if (aOrg[molcounter].molType == Constants.EFFECTOR) {
                        res.write("$canvas->createText(" + (mx + molsize / 2 - 1) + "," + (my + molsize / 2 - 1)
                                + ",-text=>'e'  , -font=>'-family times', -font=>'-size 14');");
                        res.newLine();
                    } else {
                        res.write("$canvas->createText(" + (mx + molsize / 2 - 1) + "," + (my + molsize / 2 - 1)
                                + ",-text=>'');");
                        res.newLine();
                    }
                    molcounter++;
                }
            }

            res.write("$canvas->update();");
            res.newLine();
            res.write("$canvas->postscript(-file=>'" + filePs + "');");
            res.newLine();
            res.write("MainLoop;");
            res.newLine();
        } catch (IOException e) {
            Errors.error("I cannot open .tk file. Create 'plotorg' directory.");
        }

        runScript(fileName);
    }

    public static int readOrganismFilePop(String[] argv, Organism org, GlobalData gd, int npop) {
        String fileName = argv[0] + "_tmp/o-" + npop;
        TokenReader reader = new TokenReader(fileName);
        int epoch = reader.nextInt("epoch");
        reader.next("error");
        while (true) {
            String token = reader.next();
            if (token == null) break;
            int i = Integer.parseInt(token);
            int j = reader.nextInt("mol");
            Molecule mol = org.ocells[i].mols[j];
            mol.molType = reader.nextInt("mol_type");
            mol.locX = reader.nextInt("loc_x");
            mol.locY = reader.nextInt("loc_y");
            mol.molShape = reader.next("mol_shape");
            mol.rActivation = reader.next("r_activation");
            mol.rInhibition = reader.next("r_inhibition");
            mol.molInReadout = reader.nextInt("mol_in_readout");
            mol.flagInhi = reader.nextInt("flag_inhi");
        }
        return epoch;
    }

    public static void saveOrganismFilePop(String[] argv, Organism org, GlobalData gd, int npop) {
        String fileName = argv[0] + "_tmp/o-" + npop;
        try {
            Files.createDirectories(Path.of(argv[0] + "_tmp"));
        } catch (IOException e) {
            Errors.error("Organism file cannot be created! " + e.getMessage());
        }
        try (BufferedWriter writer = new BufferedWriter(new OutputStreamWriter(Files.newOutputStream(Path.of(fileName)), StandardCharsets.UTF_8))) {
            writer.write(Integer.toString(gd.actualIter));
            writer.newLine();
            writer.write(hypernetwork.util.CFormat.g(gd.gError));
            writer.newLine();
            for (int i = 1; i <= org.ncells; i++) {
                for (int j = 1; j <= org.ocells[i].cellNMolec; j++) {
                    Molecule mol = org.ocells[i].mols[j];
                    writer.write(i + "\t" + j + "\t" + mol.molType + "\t" + mol.locX + "\t" + mol.locY + "\t");
                    writer.write(nullToEmpty(mol.molShape) + "\t");
                    writer.write(nullToEmpty(mol.rActivation) + "\t");
                    writer.write(nullToEmpty(mol.rInhibition) + "\t");
                    writer.write(mol.molInReadout + "\t" + mol.flagInhi);
                    writer.newLine();
                }
            }
        } catch (IOException e) {
            Errors.error("Organism file cannot be created! " + e.getMessage());
        }
    }

    private static void copyToCharArray(String src, char[] dest) {
        for (int i = 0; i < dest.length; i++) dest[i] = '\0';
        int len = Math.min(src.length(), dest.length);
        for (int i = 0; i < len; i++) dest[i] = src.charAt(i);
    }

    private static String nullToEmpty(String value) {
        return value == null ? "" : value;
    }

    private static void runScript(String scriptPath) {
        try {
            ProcessBuilder chmod = new ProcessBuilder("chmod", "oug+x", scriptPath);
            Process chmodProc = chmod.start();
            chmodProc.waitFor();
        } catch (IOException | InterruptedException ignored) {
            // best-effort
        }

        try {
            ProcessBuilder pb = new ProcessBuilder(scriptPath);
            pb.inheritIO();
            Process proc = pb.start();
            int code = proc.waitFor();
            // Like the C++ version, stop only when the plot window was closed with
            // SIGHUP or SIGINT (the JDK reports a signal as 128 + its number).
            // Any other failure, such as Perl/Tk not being installed, is ignored.
            if (code == 128 + 1 || code == 128 + 2) Errors.error("Program canceled by Ctrl-Break.");
        } catch (IOException e) {
            // system() in C++ also just returns when the script cannot be started
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            Errors.error("Program canceled by Ctrl-Break.");
        }
    }

    private static final class TokenReader {
        private final BufferedReader reader;
        private final List<String> buffer = new ArrayList<>();

        TokenReader(String filePath) {
            try {
                reader = Files.newBufferedReader(Path.of(filePath), StandardCharsets.UTF_8);
            } catch (IOException e) {
                throw new IllegalStateException("Error: " + e.getMessage(), e);
            }
        }

        String next() {
            while (buffer.isEmpty()) {
                String line = readLine();
                if (line == null) return null;
                String stripped = stripComments(line);
                if (stripped.isBlank()) continue;
                for (String token : stripped.split("\\s+")) {
                    if (!token.isEmpty()) buffer.add(token);
                }
            }
            return buffer.remove(0);
        }

        String next(String context) {
            String value = next();
            if (value == null) Errors.error("Unexpected end of file while reading " + context);
            return value;
        }

        int nextInt(String context) {
            return Integer.parseInt(next(context));
        }

        float nextFloat(String context) {
            return Float.parseFloat(next(context));
        }

        void skipLine() {
            buffer.clear();
        }

        private String readLine() {
            try {
                return reader.readLine();
            } catch (IOException e) {
                throw new IllegalStateException("Error: " + e.getMessage(), e);
            }
        }

        private String stripComments(String line) {
            int idx = line.indexOf("//");
            if (idx >= 0) return line.substring(0, idx);
            return line;
        }
    }
}
