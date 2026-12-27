package hypernetwork.model;

import java.util.ArrayList;
import java.util.List;

public class Cell {
    public long cellId;
    public int cellType;
    public int cellNMolec;
    public int cellNRMol;
    public int cellNIMol;
    public int cellNEMol;
    public int cellNReadout;
    public int x;
    public int y;
    public int locX;
    public int locY;
    public int topology;
    public int pInhibitors;
    public int thresholdActivation;
    public int thresholdInhibition;
    public int isActive;
    public int globCvActivations;
    public int globCvInhibitions;
    public Molecule[] mols;
    public List<Long> interactionCell = new ArrayList<>();
    public List<Long> readout = new ArrayList<>();
}
