package hypernetwork;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

import static org.junit.jupiter.api.Assertions.assertEquals;

/** With the same seeds, the parallel GA must give exactly the same run as the sequential one. */
class HyperTrainGAParallelTest {

    @Test
    void sameRunAsSequential(@TempDir Path dir) throws IOException {
        Path seq = dir.resolve("seq");
        Path par = dir.resolve("par");
        List<String> a = run(seq, false);
        List<String> b = run(par, true);
        assertEquals(a, b, "results file");
        assertEquals(Files.readString(seq.resolve("p.txt-organism.txt")), Files.readString(par.resolve("p.txt-organism.txt")), "organism");
    }

    private static List<String> run(Path dir, boolean parallel) throws IOException {
        Files.createDirectories(dir);
        Path param = dir.resolve("p.txt");
        Path data = dir.resolve("data");
        Files.writeString(param, golden("param4-2-seed12345.txt"));
        Files.writeString(data, golden("data4parity"));
        Path res = dir.resolve("res.txt");
        String[] args = {param.toString(), data.toString(), "3000", res.toString(), "10"};
        if (parallel) HyperTrainGAParallel.main(args); else HyperTrainGA.main(args);
        // drop run time and the time per phase, which change from run to run
        return Files.readAllLines(res).stream()
                .filter(l -> !l.startsWith("## Runtime") && !l.startsWith("## Time") && !l.startsWith("## Started") && !l.startsWith("## Ended"))
                .toList();
    }

    private static String golden(String name) throws IOException {
        try (InputStream in = HyperTrainGAParallelTest.class.getResourceAsStream("/golden/" + name)) {
            if (in == null) throw new IOException("missing golden file " + name);
            return new String(in.readAllBytes(), StandardCharsets.UTF_8);
        }
    }
}
