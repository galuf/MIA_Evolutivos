package hypernetwork.util;

public final class Errors {
    private Errors() {}

    public static void error(String message) {
        throw new IllegalStateException("Error: " + message);
    }

    public static void error(String message, String message2) {
        throw new IllegalStateException("Error: " + message + " " + message2);
    }

    public static void error(String message, int n) {
        throw new IllegalStateException("Error: " + message + " " + n);
    }

    public static void warning(String message) {
        System.err.println("Warning: " + message);
    }

    public static void warning(String message, float data) {
        System.err.println("Warning: " + message + " " + data);
    }

    public static void warning(String message, String message2) {
        System.err.println("Warning: " + message + " " + message2);
    }
}
