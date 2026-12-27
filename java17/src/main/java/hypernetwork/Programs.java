package hypernetwork;

import hypernetwork.util.Errors;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;

/** Small helpers shared by the command-line programs. */
final class Programs {
    private Programs() {
    }

    /** Reads the first integer of a data file (the number of vectors), like {@code ifstream >> cc}. */
    static int readFirstInt(String filePath) {
        try {
            String text = Files.readString(Path.of(filePath), StandardCharsets.ISO_8859_1).trim();
            if (text.isEmpty()) return 0;
            return Integer.parseInt(text.split("\\s+", 2)[0]);
        } catch (IOException | NumberFormatException e) {
            Errors.error("Cannot find input vector file");
            return 0;
        }
    }
}
