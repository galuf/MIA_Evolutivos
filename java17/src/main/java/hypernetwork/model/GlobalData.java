package hypernetwork.model;

public class GlobalData implements Cloneable {
    public int numberOfCells;
    public int totalNumberOfMolecules;
    public int nInputV;
    public long cTime;
    public long initialTimeVector;
    public int shapeSize;
    public int thresholdActivation;
    public int thresholdInhibition;
    public float minimalGlobalError;
    public int nIter;
    public int actualIter;
    public int inputStringLength;
    public int outputStringLength;
    public int fractionInputVector;
    public float mutationRateMolCell;
    public float mutationRateAtomMol;
    public int counterMutatedMolecules;
    public int currentInputVector;
    public int lookat;
    public double gErrorStep;
    public double gError;
    public long seed1;
    public long seed2;
    public int nTry;

    /** Field-by-field copy (all fields are primitives). */
    public GlobalData copy() {
        try {
            return (GlobalData) super.clone();
        } catch (CloneNotSupportedException e) {
            throw new AssertionError(e);
        }
    }
}
