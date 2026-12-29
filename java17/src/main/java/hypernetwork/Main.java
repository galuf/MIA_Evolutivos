package hypernetwork;

import java.util.Arrays;

/**
 * Single entry point for the jar: {@code java -jar hypernetwork.jar <program> <arguments...>}.
 * The program names are the same as the original C++ executables.
 */
public final class Main {
    private Main() {
    }

    public static void main(String[] args) {
        if (args.length == 0) {
            usage();
            System.exit(1);
        }
        String[] rest = Arrays.copyOfRange(args, 1, args.length);
        switch (args[0]) {
            case "hypertrain2" -> HyperTrain2.main(rest);
            case "hypertrain22" -> HyperTrain22.main(rest);
            case "hypertrainp" -> HyperTrainP.main(rest);
            case "hypertrainpi" -> HyperTrainPIslands.main(rest);
            case "hypertrainpm" -> HyperTrainPMemetic.main(rest);
            case "hypertrainp2" -> HyperTrainP2.main(rest);
            case "hypertrainp3" -> HyperTrainP3.main(rest);
            case "hypertrainga" -> HyperTrainGA.main(rest);
            case "hypertraingap" -> HyperTrainGAParallel.main(rest);
            case "hypertraingai" -> HyperTrainGAIslands.main(rest);
            case "hypertest" -> HyperTest.main(rest);
            default -> {
                usage();
                System.exit(1);
            }
        }
    }

    private static void usage() {
        System.err.println("Usage: java -jar hypernetwork.jar <program> <arguments>");
        System.err.println("  hypertrain2  parameter_file input_file #epochs result_file [1|2]");
        System.err.println("  hypertrain22 parameter_file input_file #epochs result_file [1|2]");
        System.err.println("  hypertrainp  parameter_file input_file #epochs result_file #population [1|2]");
        System.err.println("  hypertrainpi parameter_file input_file #epochs result_file #population #islands #migration_interval [1]");
        System.err.println("  hypertrainpm parameter_file input_file #epochs result_file #population #islands #interval [1]   (memetic)");
        System.err.println("  hypertrainp2 parameter_file input_file #epochs result_file #population [1|2]");
        System.err.println("  hypertrainp3 parameter_file input_file #epochs result_file #population [1|2]");
        System.err.println("  hypertrainga parameter_file input_file #epochs result_file #population [1]");
        System.err.println("  hypertraingap parameter_file input_file #epochs result_file #population [1]   (parallel)");
        System.err.println("  hypertraingai parameter_file input_file #epochs result_file #population #islands #migration_interval [1]");
        System.err.println("  hypertest    parameter_file input_file plotting(1|2)");
    }
}
