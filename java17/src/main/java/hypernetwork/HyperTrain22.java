package hypernetwork;

/**
 * Port of hypertrain22.cc: the same hill climbing as HyperTrain2, plus an
 * adaptive mutation rate. After 1500 epochs without improvement the rate goes
 * up by (1 - best) while best &lt; 0.9, and down by 5 * (1 - best) once best &gt;= 0.9.
 *
 * Usage: parameter_file input_file #epochs result_file [1 = display learning, 2 = plot organism]
 */
public class HyperTrain22 extends HyperTrain2 {
    public static void main(String[] args) {
        new HyperTrain22().run(args);
    }

    @Override
    protected boolean adaptive() {
        return true;
    }
}
