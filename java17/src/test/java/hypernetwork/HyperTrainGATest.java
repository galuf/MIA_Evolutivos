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

/** The genetic algorithm learns 4-bit parity, repeats itself with the same seeds, and hypertest can read its organism. */
class HyperTrainGATest {

    @Test
    void learnsParityAndIsRepeatable(@TempDir Path dir) throws IOException {
        List<String> first = train(dir.resolve("a"));
        List<String> second = train(dir.resolve("b"));
        assertEquals(first, second, "same seeds must give the same run");

        String last = first.get(first.size() - 1);
        assertEquals("1", last.split("\t")[1], "should reach 100% on 4-bit parity");
        assertTrue(Integer.parseInt(last.split("\t")[0]) <= 1000, "should solve it within 1000 epochs");
    }

    private static List<String> train(Path dir) throws IOException {
        Files.createDirectories(dir);
        Path param = dir.resolve("p.txt");
        Path data = dir.resolve("data");
        Files.writeString(param, golden("param4-2-seed12345.txt"));
        Files.writeString(data, golden("data4parity"));
        Path res = dir.resolve("res.txt");
        HyperTrainGA.main(new String[]{param.toString(), data.toString(), "3000", res.toString(), "10"});
        assertTrue(Files.exists(Path.of(param + "-organism.txt")), "organism file for hypertest");
        return Files.readAllLines(res).stream().filter(l -> !l.startsWith("##")).toList();
    }

    private static String golden(String name) throws IOException {
        try (InputStream in = HyperTrainGATest.class.getResourceAsStream("/golden/" + name)) {
            if (in == null) throw new IOException("missing golden file " + name);
            return new String(in.readAllBytes(), StandardCharsets.UTF_8);
        }
    }
}
