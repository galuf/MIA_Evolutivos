package hypernetwork;

import hypernetwork.io.FileMag04;
import hypernetwork.model.AS;
import hypernetwork.model.ArrayAux;
import hypernetwork.model.GlobalData;
import hypernetwork.model.MolTmp;
import hypernetwork.model.Organism;
import hypernetwork.sim.SimFunc04;
import hypernetwork.util.CFormat;
import hypernetwork.util.Errors;

import java.io.BufferedInputStream;
import java.io.BufferedWriter;
import java.io.DataInputStream;
import java.io.IOException;
import java.io.OutputStreamWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;

public class HyperTrainP2 {

    public static void main(String[] args) {
        new HyperTrainP2().run(args);
    }

    // Helper class for sorting (error/performance, originalIndex)
    private static class OrganismPerformance {
        double performance;
        int originalIndex;
        
        OrganismPerformance(double performance, int originalIndex) {
            this.performance = performance;
            this.originalIndex = originalIndex;
        }
    }

    public void run(String[] args) {
        long initime = System.currentTimeMillis() / 1000L;
        long fintime;
        String mytime1 = CFormat.asctime();
        String mytime2;

        final int maxcolsaveres = 10;

        Organism org = new Organism();
        Organism orgBest = new Organism();
        int terminaC = 0;
        int i, ii, ll, cc;
        int npop = 50;
        final int MAXPOP = 2000;
        GlobalData gd = new GlobalData();

        // Random generator initialization
        CRan32 rnd = new CRan32(initime, (System.currentTimeMillis() / 1000L) + 999);
        
        if ((args.length < 5) || (args.length > 7)) {
            Errors.error("Input: parameter_file input_file #epochs result_file #population [Optional plotting: 1 =display learning, 2 =Plot organism]");
        }

        gd.actualIter = 1;
        gd.nIter = Integer.parseInt(args[2]);
        if (gd.nIter <= 0) Errors.error("Number of iterations should be > 0");

        FileMag04.readParametersFile(args[0], org, gd, rnd);
        ArrayAux[] aOrg = new ArrayAux[gd.totalNumberOfMolecules + 1];

        final short lengthResultArray = 100;
        double[][] saveres = new double[lengthResultArray][maxcolsaveres];

        cc = readFirstInt(args[1]);
        if (cc <= 0) Errors.error("Number of input vectors should be greather than zero ");
        gd.nInputV = cc;

        try (BufferedWriter fileResults = new BufferedWriter(new OutputStreamWriter(Files.newOutputStream(Path.of(args[3])), StandardCharsets.UTF_8))) {
            npop = Integer.parseInt(args[4]);
            if (npop > MAXPOP) Errors.error("Population should be <= ", MAXPOP);
            if (npop < 2) Errors.error("Population should be >= 2");
            if (gd.shapeSize > Constants.MAX_MOLECULE_DOMAIN) Errors.error("Molecule domain too long. Increase max_molecule_domain constant.");

            gd.lookat = 0;
            if (args.length > 5) gd.lookat = Integer.parseInt(args[5]);
            if ((gd.lookat > 2) || (gd.lookat < 0)) Errors.error("Optional plotting parameter should be 0, 1 or 2.");

            AS[] inputV = new AS[cc + 1];
            AS[] desiredV = new AS[cc + 1];
            FileMag04.readInputFile(args[1], inputV, desiredV, gd);
            AS[] outputV = new AS[gd.nInputV + 1];

            MolTmp[] molist = new MolTmp[npop * gd.totalNumberOfMolecules];
            double[] epop = new double[MAXPOP]; // Java initialized to 0.0

            gd.gError = 0.0;
            gd.gErrorStep = 0.0;
            gd.cTime = 0;
            gd.nTry = 1;
            
            SimFunc04.warmingUpRandom(rnd);
            SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, org, gd);
            SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, org, gd);
            SimFunc04.setReadoutMoleculesRandom(org, rnd);
            SimFunc04.setInhibitorMolecules(org, gd, rnd);

            SimFunc04.createCopyOrganism(orgBest, org);
            gd.gErrorStep = gd.gError;

            // Population array initialization
            int select = npop;
            int pasan = (int) (20 * npop / 100);
            int mutan = (int) (60 * npop / 100);
            int cruce = npop - pasan - mutan;
            
            Organism[] orgs = new Organism[select];
            for(int k=0; k<select; k++) {
                orgs[k] = new Organism();
                SimFunc04.createCopyOrganism(orgs[k], org);
            }

            if (gd.lookat == 2) System.out.println("Press Ctrl-Break to end the simulation or Continue.");
            
            int nmolchanged;
            i = gd.actualIter;
            ii = 0;
            double currentbest = 0.0;
            int pointobest = 0;
            @SuppressWarnings("unused")
            int counterbest = 0;
            
            int nmolp, totalncells, totalnmol, ncell, ncurrmol;
            if (gd.lookat == 1)
                System.out.println("#Epoch \t [Population performance] \t -> [best performer] ");
            
            int estancamiento = 0;
            float mutacion = gd.mutationRateMolCell;
            
            List<OrganismPerformance> v = new ArrayList<>();

            // Initial Heavy Mutation Phase (Modificacion 1)
            gd.mutationRateMolCell = 100;
            totalncells = org.ncells;
            for (int p = 1; p < select; p++) {
                do {
                    nmolchanged = SimFunc04.changeMolStructureProb(orgBest, gd, rnd);
                } while (nmolchanged == 0);
                SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, orgBest, gd);
                SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, orgBest, gd);
                
                SimFunc04.justCopyOrganism(orgs[p], orgBest);
            }
            SimFunc04.justCopyOrganism(orgBest, orgs[0]);
            gd.mutationRateMolCell = mutacion;
            // End Modificacion 1

            int pasanRef = pasan;
            int p;

            while ((i <= gd.nIter) && (terminaC == 0)) {
                gd.actualIter = i;

                // Random crossover point
                int puntoCruce = (int) rnd.next(10, gd.totalNumberOfMolecules - 10);

                SimFunc04.justCopyOrganism(org, orgBest);
                
                totalncells = org.ncells;

                // 1. Pass the best ones (Elitism)
                // Copy genomes from orgs[0..pasan-1] to molist
                for (int j = 0; j < pasan; j++) {
                    ncurrmol = j * gd.totalNumberOfMolecules;
                    for (ncell = 1; ncell <= totalncells; ncell++) {
                        totalnmol = org.ocells[ncell].cellNMolec;
                        for (nmolp = 1; nmolp <= totalnmol; nmolp++) {
                            ensureMolTmp(molist, ncurrmol);
                            molist[ncurrmol].molShape = orgs[j].ocells[ncell].mols[nmolp].molShape;
                            molist[ncurrmol].rActivation = orgs[j].ocells[ncell].mols[nmolp].rActivation;
                            molist[ncurrmol].rInhibition = orgs[j].ocells[ncell].mols[nmolp].rInhibition;
                            ncurrmol++;
                        }
                    }
                }

                // 2. Mutate (Standard Mutation)
                // Mutate the best ones and put them in the next slots of molist
                for (int j = 0; j < (npop - pasan - cruce); j++) {
                    int indice = j % pasan;
                    SimFunc04.justCopyOrganism(orgBest, orgs[indice]);
                    
                    do {
                        nmolchanged = SimFunc04.changeMolStructureProb(orgBest, gd, rnd);
                    } while (nmolchanged == 0);
                    SimFunc04.updateCellsNum(Constants.INPUT, Constants.INPUT, orgBest, gd);
                    SimFunc04.updateCellsNum(Constants.INPUT_OUTPUT, Constants.INPUT, orgBest, gd);

                    ncurrmol = (pasan + j) * gd.totalNumberOfMolecules;
                    for (ncell = 1; ncell <= totalncells; ncell++) {
                        totalnmol = org.ocells[ncell].cellNMolec;
                        for (nmolp = 1; nmolp <= totalnmol; nmolp++) {
                            ensureMolTmp(molist, ncurrmol);
                            molist[ncurrmol].molShape = orgBest.ocells[ncell].mols[nmolp].molShape;
                            molist[ncurrmol].rActivation = orgBest.ocells[ncell].mols[nmolp].rActivation;
                            molist[ncurrmol].rInhibition = orgBest.ocells[ncell].mols[nmolp].rInhibition;
                            ncurrmol++;
                        }
                    }
                }

                // 3. Crossover
                int contador = 0;
                for (p = npop - cruce; p < npop; p++) {
                    ncurrmol = p * gd.totalNumberOfMolecules;
                    int startOfOrg = p * gd.totalNumberOfMolecules;
                    
                    for (ncell = 1; ncell <= totalncells; ncell++) {
                        totalnmol = org.ocells[ncell].cellNMolec;
                        for (nmolp = 1; nmolp <= totalnmol; nmolp++) {
                            ensureMolTmp(molist, ncurrmol);
                            
                            // Check relative position for crossover point
                            if (ncurrmol < startOfOrg + puntoCruce) {
                                // Take from orgs[contador]
                                molist[ncurrmol].molShape = orgs[contador].ocells[ncell].mols[nmolp].molShape;
                                molist[ncurrmol].rActivation = orgs[contador].ocells[ncell].mols[nmolp].rActivation;
                                molist[ncurrmol].rInhibition = orgs[contador].ocells[ncell].mols[nmolp].rInhibition;
                                ncurrmol++;
                            } else {
                                // Take from random organism in range [pasan+1, npop-cruce]
                                int orgCruce = (int) rnd.next(pasan + 1, npop - cruce);
                                // Safety check for orgCruce bounds
                                if (orgCruce >= select) orgCruce = select - 1; 

                                molist[ncurrmol].molShape = orgs[orgCruce].ocells[ncell].mols[nmolp].molShape;
                                molist[ncurrmol].rActivation = orgs[orgCruce].ocells[ncell].mols[nmolp].rActivation;
                                molist[ncurrmol].rInhibition = orgs[orgCruce].ocells[ncell].mols[nmolp].rInhibition;
                                ncurrmol++;
                            }
                        }
                    }
                    contador++;
                }

                // Evaluate the population in Molist
                if (gd.lookat == 1) System.out.print(String.format("%d\t", i));
                
                for (p = 0; p < npop; p++) {
                    ncurrmol = p * gd.totalNumberOfMolecules;
                    
                    // Recover organism p from molist to orgBest
                    for (ncell = 1; ncell <= totalncells; ncell++) {
                        totalnmol = org.ocells[ncell].cellNMolec;
                        for (nmolp = 1; nmolp <= totalnmol; nmolp++) {
                            orgBest.ocells[ncell].mols[nmolp].molShape = molist[ncurrmol].molShape;
                            orgBest.ocells[ncell].mols[nmolp].rActivation = molist[ncurrmol].rActivation;
                            orgBest.ocells[ncell].mols[nmolp].rInhibition = molist[ncurrmol].rInhibition;
                            ncurrmol++;
                        }
                    }
                    
                    SimFunc04.fillRelationArray(orgBest, gd, aOrg);
                    SimFunc04.setMoleculesInitial(orgBest, aOrg);
                    SimFunc04.setCountersInitial(orgBest);
                    epop[p] = SimFunc04.epochPop(orgBest, gd, inputV, outputV, desiredV, rnd, aOrg, Constants.TRAIN);
                    
                    if (gd.lookat == 1) System.out.print(String.format("%2s\t", CFormat.g(epop[p], 2)));
                }

                // Sorting population
                v.clear();
                // Store {performance, rotatedIndex}
                // Rotated index logic from C++: (i + (npop+1) - pasan) % (npop+1) ... 
                // Wait, C++ uses `(i+(npop+1)-pasan)%(npop+1)` as the stored index value.
                // And then retrieves it. This rotation seems to handle the fact that we put elites first?
                // Actually, let's just store the real index `p`. The C++ rotation logic might be artifactual or specific to how they tracked lineage.
                // However, later: `pointobest = (v[0].second+pasan)%(npop+1);`
                // If I store `p`, I should just use `p`.
                // Let's implement the C++ logic exactly to be safe, assuming there's a reason.
                // C++: v.push_back({epop[i],(i+(npop+1)-pasan)%(npop+1)});
                
                for(int k=0; k<npop; k++) {
                    int rotatedIndex = (k + (npop + 1) - pasan) % (npop + 1);
                    v.add(new OrganismPerformance(epop[k], rotatedIndex));
                }

                // Sort: Descending performance. If equal, ascending index.
                v.sort((a, b) -> {
                    if (a.performance == b.performance) {
                        return Integer.compare(a.originalIndex, b.originalIndex);
                    }
                    return Double.compare(b.performance, a.performance); // Descending
                });

                // Retrieve best index
                pointobest = (v.get(0).originalIndex + pasan) % (npop + 1);

                // Update orgs[] array with the Sorted Population (Best genomes to orgs[0], orgs[1]...)
                // Modificado section in C++
                for (int k = 0; k < select; k++) {
                    // Reconstruct index from sorted list
                    int originalP = (v.get(k).originalIndex + pasan) % (npop + 1);
                    
                    ncurrmol = originalP * gd.totalNumberOfMolecules;
                    
                    for (ncell = 1; ncell <= totalncells; ncell++) {
                        totalnmol = org.ocells[ncell].cellNMolec;
                        for (nmolp = 1; nmolp <= totalnmol; nmolp++) {
                            orgs[k].ocells[ncell].mols[nmolp].molShape = molist[ncurrmol].molShape;
                            orgs[k].ocells[ncell].mols[nmolp].rActivation = molist[ncurrmol].rActivation;
                            orgs[k].ocells[ncell].mols[nmolp].rInhibition = molist[ncurrmol].rInhibition;
                            ncurrmol++;
                        }
                    }
                }
                
                // Stagnation Logic
                if (currentbest < v.get(0).performance) {
                    estancamiento = 0;
                    gd.mutationRateMolCell = mutacion;
                    pasan = pasanRef;
                }
                currentbest = v.get(0).performance;
                
                estancamiento++;
                
                if (estancamiento % 1000 == 0 && epop[pointobest] <= 0.95) {
                    if (npop <= 20) {
                        pasan = 1;
                        if (estancamiento % 2000 == 0) {
                            pasan = pasanRef;
                        }
                    }
                    gd.mutationRateMolCell += (float) (2 * (1 - epop[pointobest]));
                    if (estancamiento % 5000 == 0) gd.mutationRateMolCell = mutacion;
                }

                if (gd.lookat == 1) System.out.println("->" + pointobest + "\t" + CFormat.g(epop[pointobest], 2));
                // The C++ version prints this line on every epoch, whatever the plotting option.
                System.out.println("Estancamiento ->" + estancamiento + " mutacion->" + CFormat.g(gd.mutationRateMolCell, gd.lookat == 1 ? 2 : 6));

                gd.gErrorStep = epop[pointobest];
                
                // Prepare best for saving
                ncurrmol = pointobest * gd.totalNumberOfMolecules;
                for (ncell = 1; ncell <= totalncells; ncell++) {
                    totalnmol = org.ocells[ncell].cellNMolec;
                    for (nmolp = 1; nmolp <= totalnmol; nmolp++) {
                        orgBest.ocells[ncell].mols[nmolp].molShape = molist[ncurrmol].molShape;
                        orgBest.ocells[ncell].mols[nmolp].rActivation = molist[ncurrmol].rActivation;
                        orgBest.ocells[ncell].mols[nmolp].rInhibition = molist[ncurrmol].rInhibition;
                        ncurrmol++;
                    }
                }

                FileMag04.saveOrganismFile(args, orgBest, gd);
                gd.gError = gd.gErrorStep;
                saveres[ii][0] = i;
                saveres[ii][1] = gd.gErrorStep;

                i++;
                ii++;
                if (ii >= lengthResultArray) {
                    for (ll = 0; ll < ii; ll++) {
                        fileResults.write(CFormat.g(saveres[ll][0]) + "\t" + CFormat.g(saveres[ll][1]));
                        fileResults.newLine();
                    }
                    ii = 0;
                }
                if ((1.0 - gd.gError) < gd.minimalGlobalError) {
                    System.err.println("\t -- OK! ");
                    terminaC = Constants.TRUE;
                }
            } // End while loop

            FileMag04.saveOrganismFile(args, orgBest, gd);
            for (ll = 0; ll < ii; ll++) {
                fileResults.write(CFormat.g(saveres[ll][0]) + "\t" + CFormat.g(saveres[ll][1]));
                fileResults.newLine();
            }

            fintime = System.currentTimeMillis() / 1000L;
            mytime2 = CFormat.asctime();
            int ntime = (int) (fintime - initime);
            int nhour = ntime / 3600;
            ntime = ntime % 3600;
            int nmin = ntime / 60;
            ntime = ntime % 60;
            int nsec = ntime;

            fileResults.write("## No. organisms: " + npop); fileResults.newLine();
            fileResults.write("## Seeds        : " + gd.seed1 + ", " + gd.seed2); fileResults.newLine();
            fileResults.write("## Runtime      : " + nhour + "h " + nmin + "m " + nsec + "s."); fileResults.newLine();
            fileResults.write("## Started at   : " + mytime1); fileResults.newLine();
            fileResults.write("## Ended at     : " + mytime2); fileResults.newLine();

            if (gd.lookat == 1) {
                System.out.println("## Runtime  : " + nhour + "h " + nmin + "m " + nsec + "s.");
            }

            SimFunc04.deleteOrganism(org);
            SimFunc04.deleteOrganism(orgBest);
            // In Java garbage collection handles orgs[], but we can nullify if we want
        } catch (IOException e) {
            Errors.error("Error opening results file");
        }
    }

    private static void ensureMolTmp(MolTmp[] list, int index) {
        if (list[index] == null) list[index] = new MolTmp();
    }

    private static int readFirstInt(String filePath) {
        try (DataInputStream in = new DataInputStream(new BufferedInputStream(Files.newInputStream(Path.of(filePath))))) {
            StringBuilder sb = new StringBuilder();
            int c;
            while ((c = in.read()) != -1) {
                if (Character.isWhitespace(c)) {
                    if (sb.length() > 0) break;
                    continue;
                }
                sb.append((char) c);
            }
            if (sb.length() == 0) return 0;
            return Integer.parseInt(sb.toString());
        } catch (IOException e) {
            Errors.error("Cannot find input vector file");
            return 0;
        }
    }
}
