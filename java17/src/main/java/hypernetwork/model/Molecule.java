package hypernetwork.model;

public class Molecule {
    public long molId;
    public String molShape;
    public String rActivation;
    public String rInhibition;
    public int molType;
    public int[] molState = new int[2];
    public int molWasActivated;
    public int molInReadout;
    public int flagInhi;
    public int pointerToAux;
    public int check;
    public int locX;
    public int locY;
}
