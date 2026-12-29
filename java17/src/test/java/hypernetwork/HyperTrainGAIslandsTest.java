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

class HyperTrainGAIslandsTest {

    /** With one island the island model is plain hypertrainga. */
    @Test
    void oneIslandIsHypertrainga(@TempDir Path dir) throws IOException {
        Path a = dir.resolve("ga");
        Path b = dir.resolve("islands");
        List<String> ga = run(a, null);
        List<String> isl = run(b, new String[]{"1", "20"});
        assertEquals(ga, isl, "results file");
        assertEquals(Files.readString(a.resolve("p.txt-organism.txt")), Files.readString(b.resolve("p.txt-organism.txt")), "organism");
    }

    /** With several islands running on threads, the same seeds give the same run. */
    @Test
    void fourIslandsAreRepeatable(@TempDir Path dir) throws IOException {
        assertEquals(run(dir.resolve("r1"), new String[]{"4", "10"}), run(dir.resolve("r2"), new String[]{"4", "10"}));
    }

    private static List<String> run(Path dir, String[] islands) throws IOException {
        Files.createDirectories(dir);
        Path param = dir.resolve("p.txt");
        Path data = dir.resolve("data");
        Files.writeString(param, golden("param4-2-seed12345.txt"));
        Files.writeString(data, golden("data4parity"));
        Path res = dir.resolve("res.txt");
        if (islands == null) {
            HyperTrainGA.main(new String[]{param.toString(), data.toString(), "1000", res.toString(), "10"});
        } else {
            HyperTrainGAIslands.main(new String[]{param.toString(), data.toString(), "1000", res.toString(), "10", islands[0], islands[1]});
        }
        // keep the epoch lines and the number of evaluations; the other footers differ between programs and runs
        return Files.readAllLines(res).stream().filter(l -> !l.startsWith("##") || l.startsWith("## Evaluations")).toList();
    }

    private static String golden(String name) throws IOException {
        try (InputStream in = HyperTrainGAIslandsTest.class.getResourceAsStream("/golden/" + name)) {
            if (in == null) throw new IOException("missing golden file " + name);
            return new String(in.readAllBytes(), StandardCharsets.UTF_8);
        }
    }
}
