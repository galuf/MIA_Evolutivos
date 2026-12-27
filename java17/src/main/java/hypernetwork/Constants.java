package hypernetwork;

public final class Constants {
    private Constants() {}

    public static final int NMAX_CHILDREN = 60;

    public static final int MAX_N_CELL_ORG = 500;
    public static final int MAX_N_MOL_CELL = 10000;

    // Cell Types
    public static final int INPUT = 1;
    public static final int METAB1 = 2;
    public static final int METAB2 = 3;
    public static final int OUTPUT = 4;
    public static final int INPUT_OUTPUT = 5;

    // molecular types
    public static final int RECEPTOR = 1;
    public static final int INTERN = 2;
    public static final int EFFECTOR = 3;

    // molecular activity types
    public static final int INHIBITORY = 2;
    public static final int NEUTRAL = 0;
    public static final int EXCITATORY = 1;

    // molecular states
    public static final int NULLSTATE = -1;
    public static final int READY = 3;
    public static final int ACTIVE = 12;
    public static final int INACTIVE = 0;
    public static final int DELAY1 = 2;
    public static final int DELAY2 = 3;
    public static final int WRONG_STATE = 99;

    public static final int MAX_INPUT_SHAPE_SIZE = 512;
    public static final int MAX_MOLECULE_DOMAIN = 50;

    public static final int TRUE = 1;
    public static final int FALSE = 0;

    public static final int TRAIN = 10;
    public static final int TEST = 11;

    public static final int NCOLS_ORG = 24;
    public static final int TOPOLOGY_RECTANGLE = 1;
    public static final int TOPOLOGY_HEXAGONAL = 2;
}
