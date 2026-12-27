package hypernetwork.model;

import java.util.ArrayList;
import java.util.List;

public class ArrayAux {
    public long molId;
    public int cellType;
    public int molType;
    public int currentState;
    public int tActivationsForIvector;
    public int nActivations;
    public int nInhibitions;
    public int[] activations = new int[8];
    public int[] inhibitions = new int[8];
    public List<Long> cellCellActivation = new ArrayList<>();
    public List<Long> cellCellInhibition = new ArrayList<>();
}
