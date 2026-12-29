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
import static org.junit.jupiter.api.Assertions.assertTrue;

class HyperTrainPMemeticTest {

    /** The islands run on threads, but the same seeds give the same run, and it learns 4-bit parity. */
    @Test
    void repeatableAndLearns(@TempDir Path dir) throws IOException {
        List<String> a = run(dir.resolve("r1"));
        List<String> b = run(dir.resolve("r2"));
        assertEquals(a, b);
        String last = a.stream().filter(l -> !l.startsWith("##")).reduce((x, y) -> y).orElseThrow();
        assertTrue(Double.parseDouble(last.split("\t")[1]) >= 0.9, "best fitness at the end: " + last);
    }

    private static List<String> run(Path dir) throws IOException {
        Files.createDirectories(dir);
        Path param = dir.resolve("p.txt");
        Path data = dir.resolve("data");
        Files.writeString(param, golden("param4-2-seed12345.txt"));
        Files.writeString(data, golden("data4parity"));
        Path res = dir.resolve("res.txt");
        HyperTrainPMemetic.main(new String[]{param.toString(), data.toString(), "400", res.toString(), "10", "4", "20"});
        return Files.readAllLines(res).stream().filter(l -> !l.startsWith("##") || l.startsWith("## Evaluations")).toList();
    }

    private static String golden(String name) throws IOException {
        try (InputStream in = HyperTrainPMemeticTest.class.getResourceAsStream("/golden/" + name)) {
            if (in == null) throw new IOException("missing golden file " + name);
            return new String(in.readAllBytes(), StandardCharsets.UTF_8);
        }
    }
}
