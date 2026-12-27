package hypernetwork.sim;

import hypernetwork.CRan32;
import hypernetwork.Constants;
import hypernetwork.io.FileMag04;
import hypernetwork.model.AS;
import hypernetwork.model.ArrayAux;
import hypernetwork.model.Cell;
import hypernetwork.model.GlobalData;
import hypernetwork.model.Molecule;
import hypernetwork.model.Organism;
import hypernetwork.util.Errors;

import java.util.ArrayList;
import java.util.List;

public final class SimFunc04 {
    private SimFunc04() {}

    private static final boolean PRINT_DEBUG = false;

    public static void warmingUpRandom(CRan32 rnd) {
        for (int i = 0; i <= 6339; i++) {
            rnd.next();
        }
    }

    public static void updateCellsNum(int cellType, int molType, Organism org, GlobalData gdata) {
        int totalCells = org.ncells;
        int d = gdata.shapeSize;
        String wordOf32 = "0".repeat(32);
        for (int ncell = 1; ncell <= totalCells; ncell++) {
            int mynum = 0;
            int totalMol = org.ocells[ncell].cellNMolec;
            if (org.ocells[ncell].cellType == cellType) {
                for (int i = 1; i <= totalMol; i++) {
                    if (org.ocells[ncell].mols[i].molType == molType) {
                        String word = int32ToString(mynum);
                        Molecule mol = org.ocells[ncell].mols[i];
                        mol.rActivation = padOrTrim(mol.rActivation, d, '0');
                        int top = (d >= 32) ? 31 : d;
                        StringBuilder sb = new StringBuilder(mol.rActivation);
                        for (int j = 0; j < top; j++) {
                            sb.setCharAt(j, word.charAt(j));
                        }
                        mol.rActivation = sb.toString();
                        mynum++;
                    }
                }
            }
        }
    }

    public static void printDataOrg(Organism org) {
        System.out.println("Organism with " + org.ncells + " cells");
        for (int i = 1; i <= org.ncells; i++) {
            Cell cell = org.ocells[i];
            System.out.println("Cell: " + i + "\tN,R,I,E: " + cell.cellNMolec + ", " + cell.cellNRMol + ", " + cell.cellNIMol + ", " + cell.cellNEMol
                    + " X,Y=" + cell.x + "," + cell.y + " LocX,Y=" + cell.locX + "," + cell.locY + " nreadout = " + cell.cellNReadout);
            System.out.print("Cell-Interactions : ");
            for (Long val : cell.interactionCell) {
                System.out.print(val + "\t");
            }
            System.out.println();
            for (int j = 1; j <= cell.cellNMolec; j++) {
                Molecule m = cell.mols[j];
                System.out.println(cell.cellId + "\t" + m.molId + "\t" + m.rActivation + "\t" + m.rInhibition + "\t" + m.molShape + "\t" + m.molType
                        + "\t" + m.flagInhi + "\t" + "x,y:" + m.locX + ", " + m.locY + " " + "\t aux:  " + m.pointerToAux
                        + "\tS:" + sizeOf(m.molShape) + "," + sizeOf(m.rActivation) + "," + sizeOf(m.rInhibition));
            }
        }
    }

    public static void printDataAux(ArrayAux[] aOrg, Organism org) {
        int molcount = 1;
        System.out.println("\nData aux");
        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            int nummol = org.ocells[ncell].cellNMolec;
            for (int in = 1; in <= nummol; in++) {
                ArrayAux aux = aOrg[molcount];
                System.out.print(molcount + ", cell,mol= " + ncell + "," + in + "\t" + aux.molId + "\t" + aux.cellType);
                System.out.print("\t" + aux.molType + "\t R A: ");
                for (int i = 0; i < 8; i++) System.out.print(aux.activations[i] + ", ");
                System.out.print("\t R I: ");
                for (int i = 0; i < 8; i++) System.out.print(aux.inhibitions[i] + ", ");
                System.out.print("\t C-C: -" + aux.cellCellActivation.size() + " = ");
                for (Long v : aux.cellCellActivation) System.out.print(v + ", ");
                System.out.println();
                molcount++;
            }
        }
    }

    public static int matchingString(String a, String b, int vecSize) {
        int r2 = 0;
        for (int r1 = 0; r1 < vecSize; r1++) {
            if (a.charAt(r1) != b.charAt(r1)) r2++;
        }
        float f1 = r2 * 100.00f / (float) vecSize;
        return (int) Math.floor(f1);
    }

    public static int matchingString(char[] a, char[] b, int vecSize) {
        int r2 = 0;
        for (int r1 = 0; r1 < vecSize; r1++) {
            if (a[r1] != b[r1]) r2++;
        }
        float f1 = r2 * 100.00f / (float) vecSize;
        return (int) Math.floor(f1);
    }

    public static void setReadoutMoleculesRandom(Organism org, CRan32 rnd) {
        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            if ((org.ocells[ncell].cellType == Constants.OUTPUT) || (org.ocells[ncell].cellType == Constants.INPUT_OUTPUT)) {
                int numReadout = org.ocells[ncell].cellNReadout;
                int numMol = org.ocells[ncell].cellNMolec;
                for (int i = 1; i <= numMol; i++) org.ocells[ncell].mols[i].molInReadout = Constants.FALSE;

                for (int i = 1; i <= numReadout; i++) {
                    boolean done = false;
                    do {
                        int value = (int) rnd.next(1, numMol);
                        if (org.ocells[ncell].mols[value].molType == Constants.INTERN) {
                            if (org.ocells[ncell].mols[value].molInReadout != Constants.TRUE) {
                                org.ocells[ncell].mols[value].molInReadout = Constants.TRUE;
                                done = true;
                            }
                        }
                    } while (!done);
                }
            }
        }
    }

    public static void setMoleculesInitial(Organism org, ArrayAux[] aOrg) {
        int molCounter = 1;
        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            int nmolecell = org.ocells[ncell].cellNMolec;
            org.ocells[ncell].isActive = 0;
            for (int i = 1; i <= nmolecell; i++) {
                org.ocells[ncell].mols[i].molWasActivated = 0;
                org.ocells[ncell].mols[i].molState[0] = Constants.READY;
                org.ocells[ncell].mols[i].molState[1] = Constants.READY;
            }
        }
        molCounter = 1;
        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            int nmolecell = org.ocells[ncell].cellNMolec;
            for (int i = 1; i <= nmolecell; i++) {
                if (aOrg[molCounter] == null) aOrg[molCounter] = new ArrayAux();
                aOrg[molCounter].currentState = Constants.READY;
                aOrg[molCounter].nActivations = 0;
                aOrg[molCounter].nInhibitions = 0;
                aOrg[molCounter].tActivationsForIvector = 0;
                molCounter++;
            }
        }
    }

    public static void setInhibitorMolecules(Organism org, GlobalData gd, CRan32 rnd) {
        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            int nmoltot = org.ocells[ncell].cellNMolec;
            for (int i = 1; i <= nmoltot; i++) org.ocells[ncell].mols[i].flagInhi = Constants.FALSE;
            int nmolstochange = (int) Math.ceil(nmoltot * (float) org.ocells[ncell].pInhibitors / 100.0f);
            if (nmolstochange <= 0) Errors.error("p_inhibitors_cell < 0 in cell ", ncell);
            if (nmolstochange > nmoltot) Errors.error("p_inhibitors_cell > 100 in cell ", ncell);
            int i = 0;
            while (i < nmolstochange) {
                int nmol = (int) rnd.next(1, nmoltot);
                if (org.ocells[ncell].mols[nmol].flagInhi != Constants.TRUE) {
                    org.ocells[ncell].mols[nmol].flagInhi = Constants.TRUE;
                    i++;
                }
            }
        }
    }

    public static void setCountersInitial(Organism org) {
        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            org.ocells[ncell].isActive = 0;
        }
    }

    public static void fillMolInteraction(int molcount, int offset, int ncell, int nmol, int nextRow, int nextCol,
                                          Organism org, GlobalData gdata, ArrayAux[] aOrg) {
        int rows = org.ocells[ncell].x;
        int cols = org.ocells[ncell].y;
        int newmol = (nextRow - 1) * cols + nextCol;
        if (newmol <= 0) Errors.error("Molecule number error!");
        if (nextRow > rows) Errors.error("Molecule larger on rows");
        if (nextCol > cols) Errors.error("Molecule larger on rows");

        int newdist = matchingString(org.ocells[ncell].mols[nmol].molShape, org.ocells[ncell].mols[newmol].rActivation, gdata.shapeSize);
        aOrg[molcount].activations[offset - 1] = 0;
        aOrg[molcount].inhibitions[offset - 1] = 0;

        if (newdist >= gdata.thresholdActivation) {
            aOrg[molcount].activations[offset - 1] = ncell * Constants.MAX_N_MOL_CELL + newmol;
        }

        if (org.ocells[ncell].mols[newmol].flagInhi == Constants.TRUE) {
            int newdistInhi = matchingString(org.ocells[ncell].mols[nmol].molShape, org.ocells[ncell].mols[newmol].rInhibition, gdata.shapeSize);
            if (newdistInhi >= org.ocells[ncell].thresholdInhibition) {
                aOrg[molcount].inhibitions[offset - 1] = ncell * Constants.MAX_N_MOL_CELL + newmol;
            }
        }
    }

    public static void fillRelationArray(Organism org, GlobalData gdata, ArrayAux[] aOrg) {
        int numcells = org.ncells;
        int molcount = 0;
        for (int ncell = 1; ncell <= numcells; ncell++) {
            int nummol = org.ocells[ncell].cellNMolec;
            for (int nmol = 1; nmol <= nummol; nmol++) {
                if (aOrg[molcount] == null) aOrg[molcount] = new ArrayAux();
                aOrg[molcount].cellCellActivation.clear();
                aOrg[molcount].cellCellInhibition.clear();
                molcount++;
            }
        }

        molcount = 1;
        for (int ncell = 1; ncell <= numcells; ncell++) {
            int nummol = org.ocells[ncell].cellNMolec;
            int rows = org.ocells[ncell].x;
            int cols = org.ocells[ncell].y;

            for (int nmol = 1; nmol <= nummol; nmol++) {
                long nmolArray = (long) ncell * Constants.MAX_N_MOL_CELL + nmol;
                if (aOrg[molcount] == null) aOrg[molcount] = new ArrayAux();
                ArrayAux aux = aOrg[molcount];
                aux.molId = nmolArray;
                aux.cellType = org.ocells[ncell].cellType;
                aux.molType = org.ocells[ncell].mols[nmol].molType;
                aux.nActivations = 0;
                aux.nInhibitions = 0;
                aux.currentState = 0;
                aux.tActivationsForIvector = 0;
                org.ocells[ncell].mols[nmol].pointerToAux = molcount;

                int mrow = org.ocells[ncell].mols[nmol].locX;
                int mcol = org.ocells[ncell].mols[nmol].locY;

                int nextx = mrow - 1; if (nextx < 1) nextx = rows;
                int nexty = mcol;
                fillMolInteraction(molcount, 1, ncell, nmol, nextx, nexty, org, gdata, aOrg);

                nextx = mrow - 1; if (nextx < 1) nextx = rows;
                nexty = mcol + 1; if (nexty > cols) nexty = 1;
                fillMolInteraction(molcount, 2, ncell, nmol, nextx, nexty, org, gdata, aOrg);

                nextx = mrow; nexty = mcol + 1; if (nexty > cols) nexty = 1;
                fillMolInteraction(molcount, 3, ncell, nmol, nextx, nexty, org, gdata, aOrg);

                nextx = mrow + 1; if (nextx > rows) nextx = 1;
                nexty = mcol + 1; if (nexty > cols) nexty = 1;
                fillMolInteraction(molcount, 4, ncell, nmol, nextx, nexty, org, gdata, aOrg);

                nextx = mrow + 1; if (nextx > rows) nextx = 1;
                nexty = mcol;
                fillMolInteraction(molcount, 5, ncell, nmol, nextx, nexty, org, gdata, aOrg);

                nextx = mrow + 1; if (nextx > rows) nextx = 1;
                nexty = mcol - 1; if (nexty < 1) nexty = cols;
                fillMolInteraction(molcount, 6, ncell, nmol, nextx, nexty, org, gdata, aOrg);

                nextx = mrow; nexty = mcol - 1; if (nexty < 1) nexty = cols;
                fillMolInteraction(molcount, 7, ncell, nmol, nextx, nexty, org, gdata, aOrg);

                nextx = mrow - 1; if (nextx < 1) nextx = rows;
                nexty = mcol - 1; if (nexty < 1) nexty = cols;
                fillMolInteraction(molcount, 8, ncell, nmol, nextx, nexty, org, gdata, aOrg);

                if ((org.ocells[ncell].cellType != Constants.OUTPUT) && (org.ocells[ncell].mols[nmol].molType == Constants.EFFECTOR)) {
                    String mol1Shape = org.ocells[ncell].mols[nmol].molShape;
                    for (Long nextCellObj : org.ocells[ncell].interactionCell) {
                        int nextcell = nextCellObj.intValue();
                        int nummolnextcell = org.ocells[nextcell].cellNMolec;
                        for (int nextreceptor = 1; nextreceptor <= nummolnextcell; nextreceptor++) {
                            if (org.ocells[nextcell].mols[nextreceptor].molType == Constants.RECEPTOR) {
                                String mol2Shape = org.ocells[nextcell].mols[nextreceptor].rActivation;
                                if (matchingString(mol1Shape, mol2Shape, gdata.shapeSize) >= gdata.thresholdActivation) {
                                    long aquinmol = (long) nextcell * Constants.MAX_N_MOL_CELL + nextreceptor;
                                    aux.cellCellActivation.add(aquinmol);
                                }
                                if (org.ocells[nextcell].mols[nextreceptor].flagInhi == Constants.TRUE) {
                                    mol2Shape = org.ocells[nextcell].mols[nextreceptor].rInhibition;
                                    if (matchingString(mol1Shape, mol2Shape, gdata.shapeSize) >= org.ocells[nextcell].thresholdInhibition) {
                                        long aquinmol = (long) nextcell * Constants.MAX_N_MOL_CELL + nextreceptor;
                                        aux.cellCellInhibition.add(aquinmol);
                                    }
                                }
                            }
                        }
                    }
                }

                molcount++;
                if (molcount > (gdata.totalNumberOfMolecules + 1)) Errors.error("mc");
            }
        }
    }

    public static int nextStateInt(int currentState) {
        if (currentState == Constants.READY) return Constants.READY;
        if (currentState == Constants.ACTIVE) return Constants.INACTIVE;
        if (currentState == Constants.INACTIVE) return Constants.READY;
        return Constants.WRONG_STATE;
    }

    public static int nextStateRec(int currentState) {
        if (currentState == Constants.READY) return Constants.READY;
        if (currentState == Constants.ACTIVE) return Constants.INACTIVE;
        if (currentState == Constants.INACTIVE) return Constants.READY;
        return Constants.WRONG_STATE;
    }

    public static void getOutputVectorOrMode(AS[] outputV, int nv, Organism org, GlobalData gd) {
        int focus = 1;
        int activateCounter;
        StringBuilder res = new StringBuilder();
        int longitud = gd.outputStringLength;
        int counter = 0;

        for (int clong = 1; clong <= longitud; clong++) {
            for (int ncell = 1; ncell <= org.ncells; ncell++) {
                String pres = "0";
                activateCounter = 0;
                if ((org.ocells[ncell].cellType == Constants.OUTPUT) || (org.ocells[ncell].cellType == Constants.INPUT_OUTPUT)) {
                    int nmolcell = org.ocells[ncell].cellNMolec;
                    for (int nmolecules = 1; nmolecules <= nmolcell; nmolecules++) {
                        if ((org.ocells[ncell].mols[nmolecules].molWasActivated >= focus)
                                && (org.ocells[ncell].mols[nmolecules].molInReadout == Constants.TRUE)) {
                            activateCounter++;
                        }
                    }
                    if (activateCounter > 0) {
                        pres = "1";
                    }
                    if (gd.lookat == 2) {
                        System.out.println(" The answer of Output activatecountercell # " + ncell + ", is: " + pres);
                    }
                    res.append(pres);
                    counter++;
                }
            }
            if (counter >= longitud) break;
        }

        if (outputV[nv] == null) outputV[nv] = new AS();
        copyToCharArray(res.toString(), outputV[nv].data);
        if (counter < longitud) Errors.error("Not enough readout molecules/output cells to obtain the output");
    }

    public static int changeMolStructureProb(Organism org, GlobalData gd, CRan32 rnd) {
        int countingmols = 0;
        int mshapeSize = gd.shapeSize;
        int fracnatom = (int) Math.floor(mshapeSize * (gd.mutationRateAtomMol / 100.00));
        if (fracnatom == 0) Errors.error("No molecule will be mutated, low mutation_rate_atom_mol ");

        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            int nummol = org.ocells[ncell].cellNMolec;
            for (int nmol = 1; nmol <= nummol; nmol++) {
                long value = rnd.next(1, 1000000);
                if (value <= (gd.mutationRateMolCell * 10000.00)) {
                    countingmols++;
                    String newMol = org.ocells[ncell].mols[nmol].molShape;
                    String newRExcit = org.ocells[ncell].mols[nmol].rActivation;
                    String newRInhib = org.ocells[ncell].mols[nmol].rInhibition;

                    StringBuilder molBuilder = new StringBuilder(newMol);
                    for (int j = 1; j <= fracnatom; j++) {
                        int natom = (int) rnd.next(0, mshapeSize - 1);
                        value = rnd.next(1, 99999);
                        molBuilder.setCharAt(natom, value > 50000 ? '0' : '1');
                    }
                    org.ocells[ncell].mols[nmol].molShape = molBuilder.toString();

                    StringBuilder excBuilder = new StringBuilder(newRExcit);
                    for (int j = 1; j <= fracnatom; j++) {
                        int natom = (int) rnd.next(0, mshapeSize - 1);
                        value = rnd.next(1, 99999);
                        excBuilder.setCharAt(natom, value > 50000 ? '0' : '1');
                    }
                    org.ocells[ncell].mols[nmol].rActivation = excBuilder.toString();

                    if (org.ocells[ncell].mols[nmol].flagInhi == Constants.TRUE) {
                        StringBuilder inhBuilder = new StringBuilder(newRInhib);
                        for (int j = 1; j <= fracnatom; j++) {
                            int natom = (int) rnd.next(0, mshapeSize - 1);
                            value = rnd.next(1, 99999);
                            inhBuilder.setCharAt(natom, value > 50000 ? '0' : '1');
                        }
                        org.ocells[ncell].mols[nmol].rInhibition = inhBuilder.toString();
                    }
                }
            }
        }
        return countingmols;
    }

    public static int findNextState(Organism org, int sstep, GlobalData gd, ArrayAux[] aOrg, boolean print) {
        int iswork = Constants.FALSE;
        int cuenta = 0;
        int molcounter = 1;

        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            for (int nmol = 1; nmol <= org.ocells[ncell].cellNMolec; nmol++) {
                int thisState = aOrg[molcounter].currentState;
                if (thisState == Constants.ACTIVE) {
                    iswork = Constants.TRUE;
                    for (int k = 0; k < 8; k++) {
                        int getnmolfromcell = aOrg[molcounter].activations[k];
                        if (getnmolfromcell > 0) {
                            int nextNm = getnmolfromcell % Constants.MAX_N_MOL_CELL;
                            int nextCell = getnmolfromcell / Constants.MAX_N_MOL_CELL;
                            int auxIndex = org.ocells[nextCell].mols[nextNm].pointerToAux;
                            aOrg[auxIndex].nActivations++;
                        }
                    }

                    for (int k = 0; k < 8; k++) {
                        int getnmolfromcell = aOrg[molcounter].inhibitions[k];
                        if (getnmolfromcell > 0) {
                            int nextNm = getnmolfromcell % Constants.MAX_N_MOL_CELL;
                            int nextCell = getnmolfromcell / Constants.MAX_N_MOL_CELL;
                            int auxIndex = org.ocells[nextCell].mols[nextNm].pointerToAux;
                            aOrg[auxIndex].nInhibitions++;
                        }
                    }

                    if ((aOrg[molcounter].cellType != Constants.OUTPUT) && (aOrg[molcounter].molType == Constants.EFFECTOR)) {
                        for (Long ref : aOrg[molcounter].cellCellActivation) {
                            int getnmolfromcell = ref.intValue();
                            if (getnmolfromcell <= 0)
                                Errors.error(" at cell cell activation, this molecule number should be > 0,");
                            int nextNm = getnmolfromcell % Constants.MAX_N_MOL_CELL;
                            int nextCell = getnmolfromcell / Constants.MAX_N_MOL_CELL;
                            int auxIndex = org.ocells[nextCell].mols[nextNm].pointerToAux;
                            aOrg[auxIndex].nActivations++;
                        }

                        for (Long ref : aOrg[molcounter].cellCellInhibition) {
                            int getnmolfromcell = ref.intValue();
                            if (getnmolfromcell <= 0)
                                Errors.error(" at cell cell inhibition, this molecule number should be > 0,");
                            int nextNm = getnmolfromcell % Constants.MAX_N_MOL_CELL;
                            int nextCell = getnmolfromcell / Constants.MAX_N_MOL_CELL;
                            int auxIndex = org.ocells[nextCell].mols[nextNm].pointerToAux;
                            aOrg[auxIndex].nInhibitions++;
                        }
                    }
                }
                molcounter++;
            }
        }

        molcounter = 1;
        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            for (int nmol = 1; nmol <= org.ocells[ncell].cellNMolec; nmol++) {
                int thisState = aOrg[molcounter].currentState;
                if (thisState == Constants.READY) {
                    if (aOrg[molcounter].nInhibitions > 0) {
                        aOrg[molcounter].currentState = Constants.INACTIVE;
                        aOrg[molcounter].tActivationsForIvector++;
                    } else if (aOrg[molcounter].nActivations > 0) {
                        aOrg[molcounter].currentState = Constants.ACTIVE;
                        aOrg[molcounter].tActivationsForIvector++;
                    }
                } else {
                    if (aOrg[molcounter].cellType == Constants.RECEPTOR)
                        aOrg[molcounter].currentState = nextStateRec(thisState);
                    else
                        aOrg[molcounter].currentState = nextStateInt(thisState);
                }

                if (((aOrg[molcounter].cellType == Constants.OUTPUT) || (aOrg[molcounter].cellType == Constants.INPUT_OUTPUT))
                        && (aOrg[molcounter].molType == Constants.EFFECTOR)
                        && (aOrg[molcounter].tActivationsForIvector > 0)) {
                    cuenta++;
                }

                molcounter++;
            }
        }

        if (iswork == Constants.FALSE) return 2;
        if (cuenta >= 1) return 1;
        return 0;
    }

    public static void spreadInfluencesOrganism(Organism org, GlobalData gd, ArrayAux[] aOrg) {
        boolean termina = false;
        int resgo0;
        boolean print = (gd.lookat == 2);
        int maxiterations = 20;
        int counter = 0;
        if (print) FileMag04.plotOrgPpm(org, gd.cTime, aOrg);

        do {
            gd.cTime = gd.cTime + 1;
            resgo0 = findNextState(org, (int) gd.cTime, gd, aOrg, print);
            if (print) FileMag04.plotOrgPpm(org, gd.cTime, aOrg);
            if (resgo0 == 1 || resgo0 == 2) termina = true;
            counter++;
            if (counter > maxiterations) termina = true;
        } while (!termina);

        int molcounter = 1;
        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            for (int nmol = 1; nmol <= org.ocells[ncell].cellNMolec; nmol++) {
                org.ocells[ncell].mols[nmol].molWasActivated = aOrg[molcounter].tActivationsForIvector;
                molcounter++;
            }
        }
    }

    public static double epochPop(Organism org, GlobalData gd, AS[] inputV, AS[] outputV, AS[] desiredV,
                                  CRan32 rnd, ArrayAux[] aOrg, int typeLoop) {
        boolean print = (gd.lookat == 2);
        for (int j = 1; j <= gd.nInputV; j++) {
            if (print) {
                System.out.println(j + "th input vector: " + toString(inputV[j], gd.inputStringLength)
                        + " Desired Output : " + toString(desiredV[j], gd.outputStringLength) + " Output: ");
            }
            gd.initialTimeVector = gd.cTime;
            gd.currentInputVector = j;
            activateInputCellsStatesWithN(inputV, j, org, gd, gd.fractionInputVector, aOrg);
            spreadInfluencesOrganism(org, gd, aOrg);
            getOutputVectorOrMode(outputV, j, org, gd);
            if (print) {
                System.out.println(" Hypernetwork output : " + toString(outputV[j], gd.outputStringLength));
                FileMag04.plotOrgPpm(org, gd.cTime, aOrg);
            }
            gd.cTime++;
            setMoleculesInitial(org, aOrg);
        }

        if (typeLoop == Constants.TRAIN)
            return evaluateGlobalError(inputV, desiredV, outputV, gd.nInputV, gd.outputStringLength, gd);
        if (typeLoop == Constants.TEST)
            return evaluateGlobalErrorTesting(inputV, desiredV, outputV, gd.nInputV, gd.outputStringLength, gd);
        return 0.0;
    }

    public static double epoch(Organism org, GlobalData gd, AS[] inputV, AS[] outputV, AS[] desiredV,
                               CRan32 rnd, ArrayAux[] aOrg, int typeLoop) {
        boolean print = (gd.lookat == 2);
        int nmolchanged;
        do {
            nmolchanged = changeMolStructureProb(org, gd, rnd);
        } while (nmolchanged == 0);

        updateCellsNum(Constants.INPUT, Constants.INPUT, org, gd);
        updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, org, gd);
        fillRelationArray(org, gd, aOrg);
        setMoleculesInitial(org, aOrg);
        gd.counterMutatedMolecules = nmolchanged;

        for (int j = 1; j <= gd.nInputV; j++) {
            if (print) {
                System.out.println(j + "th input vector: " + toString(inputV[j], gd.inputStringLength)
                        + " Desired Output : " + toString(desiredV[j], gd.outputStringLength) + " Output: ");
            }
            gd.initialTimeVector = gd.cTime;
            gd.currentInputVector = j;
            activateInputCellsStatesWithN(inputV, j, org, gd, gd.fractionInputVector, aOrg);
            spreadInfluencesOrganism(org, gd, aOrg);
            getOutputVectorOrMode(outputV, j, org, gd);
            if (print) {
                System.out.println(" Hypernetwork output : " + toString(outputV[j], gd.outputStringLength));
                FileMag04.plotOrgPpm(org, gd.cTime, aOrg);
            }
            gd.cTime++;
            setMoleculesInitial(org, aOrg);
        }

        if (typeLoop == Constants.TRAIN)
            return evaluateGlobalError(inputV, desiredV, outputV, gd.nInputV, gd.outputStringLength, gd);
        if (typeLoop == Constants.TEST)
            return evaluateGlobalErrorTesting(inputV, desiredV, outputV, gd.nInputV, gd.outputStringLength, gd);
        return 0.0;
    }

    public static void deleteOrganism(Organism org) {
        if (org == null || org.ocells == null) return;
        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            if (org.ocells[ncell] != null) {
                org.ocells[ncell].interactionCell.clear();
                org.ocells[ncell].readout.clear();
                org.ocells[ncell].mols = null;
            }
        }
        org.ocells = null;
    }

    public static void activateInputCellsStatesWithN(AS[] inputV, int jv, Organism org, GlobalData gd, int nsize, ArrayAux[] aOrg) {
        String origStr = toString(inputV[jv], gd.inputStringLength);
        if (origStr.length() != gd.inputStringLength) Errors.error("Input string wrong ");

        int offset = 0;
        for (int ncell = 1; ncell <= org.ncells; ncell++) {
            if ((org.ocells[ncell].cellType == Constants.INPUT) || (org.ocells[ncell].cellType == Constants.INPUT_OUTPUT)) {
                String mystring = "";
                if (offset < origStr.length()) {
                    int end = Math.min(offset + nsize, origStr.length());
                    mystring = origStr.substring(offset, end);
                }
                if (mystring.length() < nsize) {
                    continue;
                }
                int donotcare = 0;
                for (int k = 0; k < nsize; k++) {
                    if (mystring.charAt(k) == 'X') donotcare = 1;
                }

                int ok = 0;
                for (int j = 1; j <= org.ocells[ncell].cellNMolec; j++) {
                    String molecule = org.ocells[ncell].mols[j].rActivation;
                    if ((org.ocells[ncell].mols[j].molType == Constants.RECEPTOR) && (org.ocells[ncell].mols[j].molState[0] == Constants.READY)) {
                        if ((donotcare == 1) || (matchingString(mystring, molecule, nsize) == 0)) {
                            if (donotcare == 0) {
                                org.ocells[ncell].mols[j].molState[0] = Constants.ACTIVE;
                                aOrg[org.ocells[ncell].mols[j].pointerToAux].currentState = Constants.ACTIVE;
                            }
                            ok = 1;
                            offset = offset + nsize;
                            org.ocells[ncell].isActive++;
                            break;
                        }
                    }
                }
                if (ok == 0) {
                    System.out.println(mystring + ", does not match any receptor on the input cells.");
                    Errors.error("No molecule was activated. Run the update_cells_num function, or increase the No. of receptor molecules in input cell ", ncell);
                }
            }
        }

        if (offset != gd.inputStringLength) {
            System.out.println("Using only a substring " + offset + " of the input string of length " + gd.inputStringLength);
            Errors.error("on input string length.");
        }
    }

    public static double evaluateGlobalError(AS[] inputV, AS[] desiredV, AS[] outputV, int nInputV, int vecSize, GlobalData gd) {
        double res = 0.00;
        for (int j = 1; j <= nInputV; j++) {
            int pres = matchingString(desiredV[j].data, outputV[j].data, vecSize);
            res = res + pres;
        }
        res = res / (double) nInputV;
        res = res / 100;
        return (1 - res);
    }

    public static double evaluateGlobalErrorTesting(AS[] inputV, AS[] desiredV, AS[] outputV, int nInputV, int vecSize, GlobalData gd) {
        double res = 0.00;
        System.out.println("Vector\t" + padLeft("Input", gd.inputStringLength + 6) + "\tDesired\tOutput \tError");
        System.out.println("No.   \t" + padLeft("Vector", gd.inputStringLength + 6) + "\tVector \tVector \t     ");
        System.out.println("------\t" + padLeft("------", gd.inputStringLength + 6) + "\t-------\t-------\t--------");

        for (int j = 1; j <= nInputV; j++) {
            int pres = matchingString(desiredV[j].data, outputV[j].data, vecSize);
            pres = (pres == 0) ? 0 : 1;
            System.out.println(j + "\t" + padLeft(toString(inputV[j], gd.inputStringLength), gd.inputStringLength + 6)
                    + "\t" + toString(desiredV[j], gd.outputStringLength) + "\t" + toString(outputV[j], gd.outputStringLength) + "\t" + pres);
            res = res + pres;
        }
        System.out.println("------\t" + padLeft("------", gd.inputStringLength + 6) + "\t-------\t-------\t--------");

        res = res / (double) nInputV;
        return (1 - res);
    }

    public static void justCopyOrganism(Organism dest, Organism orig) {
        int numcells = orig.ncells;
        dest.ncells = orig.ncells;

        for (int ncell = 1; ncell <= numcells; ncell++) {
            Cell src = orig.ocells[ncell];
            Cell dst = dest.ocells[ncell];
            dst.cellId = src.cellId;
            dst.cellNMolec = src.cellNMolec;
            dst.cellType = src.cellType;
            dst.cellNRMol = src.cellNRMol;
            dst.cellNEMol = src.cellNEMol;
            dst.cellNIMol = src.cellNIMol;
            dst.pInhibitors = src.pInhibitors;
            dst.cellNReadout = src.cellNReadout;
            dst.readout = new ArrayList<>(src.readout);
            dst.x = src.x;
            dst.y = src.y;
            dst.locX = src.locX;
            dst.locY = src.locY;
            dst.topology = src.topology;
            dst.thresholdActivation = src.thresholdActivation;
            dst.thresholdInhibition = src.thresholdInhibition;
            dst.interactionCell = new ArrayList<>(src.interactionCell);
            dst.isActive = src.isActive;
            for (int i = 1; i <= dst.cellNMolec; i++) {
                Molecule sm = src.mols[i];
                Molecule dm = dst.mols[i];
                dm.molId = sm.molId;
                dm.molShape = sm.molShape;
                dm.rActivation = sm.rActivation;
                dm.rInhibition = sm.rInhibition;
                dm.molType = sm.molType;
                dm.flagInhi = sm.flagInhi;
                dm.molState[0] = sm.molState[0];
                dm.molState[1] = sm.molState[1];
                dm.molWasActivated = 0;
                dm.locX = sm.locX;
                dm.locY = sm.locY;
                dm.molInReadout = sm.molInReadout;
                dm.pointerToAux = sm.pointerToAux;
            }
        }
    }

    public static void createCopyOrganism(Organism dest, Organism orig) {
        int numcells = orig.ncells;
        dest.ncells = orig.ncells;
        dest.ocells = new Cell[numcells + 1];
        for (int ncell = 1; ncell <= numcells; ncell++) {
            Cell newCell = new Cell();
            newCell.mols = new Molecule[orig.ocells[ncell].cellNMolec + 1];
            for (int i = 1; i <= orig.ocells[ncell].cellNMolec; i++) {
                newCell.mols[i] = new Molecule();
            }
            Cell src = orig.ocells[ncell];
            newCell.cellId = src.cellId;
            newCell.cellNMolec = src.cellNMolec;
            newCell.cellType = src.cellType;
            newCell.cellNRMol = src.cellNRMol;
            newCell.cellNEMol = src.cellNEMol;
            newCell.cellNIMol = src.cellNIMol;
            newCell.pInhibitors = src.pInhibitors;
            newCell.cellNReadout = src.cellNReadout;
            newCell.readout = new ArrayList<>(src.readout);
            newCell.x = src.x;
            newCell.y = src.y;
            newCell.locX = src.locX;
            newCell.locY = src.locY;
            newCell.topology = src.topology;
            newCell.thresholdActivation = src.thresholdActivation;
            newCell.thresholdInhibition = src.thresholdInhibition;
            newCell.interactionCell = new ArrayList<>(src.interactionCell);
            newCell.isActive = src.isActive;

            for (int i = 1; i <= src.cellNMolec; i++) {
                Molecule sm = src.mols[i];
                Molecule dm = newCell.mols[i];
                dm.molId = sm.molId;
                dm.molType = sm.molType;
                dm.molShape = sm.molShape;
                dm.rActivation = sm.rActivation;
                dm.rInhibition = sm.rInhibition;
                dm.flagInhi = sm.flagInhi;
                dm.molState[0] = sm.molState[0];
                dm.molState[1] = sm.molState[1];
                dm.molWasActivated = sm.molWasActivated;
                dm.locX = sm.locX;
                dm.locY = sm.locY;
                dm.molInReadout = sm.molInReadout;
                dm.pointerToAux = sm.pointerToAux;
            }
            dest.ocells[ncell] = newCell;
        }
    }

    public static void updateDistances(Organism org, GlobalData gdata, ArrayAux[] aOrg) {
        throw new UnsupportedOperationException("update_distances is not implemented in original simfunc04.cc");
    }

    public static int matchingStringInt(int a, int b, int vecSize) {
        throw new UnsupportedOperationException("matching_string_int is not implemented in original simfunc04.cc");
    }

    private static String int32ToString(int n) {
        StringBuilder sb = new StringBuilder("0".repeat(32));
        for (int i = 31; i >= 0; i--) {
            int bit = ((n >> i) & 1);
            sb.setCharAt(i, bit == 0 ? '0' : '1');
        }
        return sb.toString();
    }

    private static String padOrTrim(String value, int length, char fill) {
        if (value == null) return String.valueOf(fill).repeat(length);
        if (value.length() == length) return value;
        if (value.length() > length) return value.substring(0, length);
        StringBuilder sb = new StringBuilder(value);
        while (sb.length() < length) sb.append(fill);
        return sb.toString();
    }

    private static String padLeft(String s, int width) {
        if (s.length() >= width) return s;
        return " ".repeat(width - s.length()) + s;
    }

    private static int sizeOf(String s) {
        return s == null ? 0 : s.length();
    }

    private static void copyToCharArray(String src, char[] dest) {
        for (int i = 0; i < dest.length; i++) dest[i] = '\0';
        int len = Math.min(src.length(), dest.length);
        for (int i = 0; i < len; i++) dest[i] = src.charAt(i);
    }

    /** Text of a vector, up to its first NUL or {@code len} characters. */
    public static String asString(AS as, int len) {
        return toString(as, len);
    }

    private static String toString(AS as, int len) {
        if (as == null || as.data == null) return "";
        StringBuilder sb = new StringBuilder(len);
        for (int i = 0; i < len && i < as.data.length; i++) {
            char c = as.data[i];
            if (c == '\0') break;
            sb.append(c);
        }
        return sb.toString();
    }
}
