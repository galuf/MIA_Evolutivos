package hypernetwork;

import hypernetwork.util.CFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.stream.Collectors;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * Checks the Java port against outputs recorded from the original C++ programs
 * (src/, commit a06695b) with the fixed seeds "12345 67890" on 4-bit parity.
 */
class MatchesCppTest {

    @Test
    void randomGeneratorGivesTheCppSequence() {
        CRan32 r = new CRan32(12345, 67890);
        long[] expected = {2026359911L, 1950599823L, 315009702L, 1105313978L, 871469535L};
        for (long e : expected) assertEquals(e, r.next());
        long[] scaled = {77, 71, 45, 5, 20};
        for (long e : scaled) assertEquals(e, r.next(1, 100));
    }

    @Test
    void numbersAreWrittenLikeCppStreams() {
        assertEquals("1", CFormat.g(1.0));
        assertEquals("0.5625", CFormat.g(0.5625));
        assertEquals("0.62", CFormat.g(0.625, 2));
        assertEquals("1.23457e+06", CFormat.g(1234567.0));
        assertEquals("1e-05", CFormat.g(1e-5));
        assertEquals("123456", CFormat.g(123456.5));
    }

    @Test
    void hillClimbingMatchesCpp(@TempDir Path dir) throws IOException {
        Path[] f = prepare(dir);
        HyperTrain2.main(new String[]{f[0].toString(), f[1].toString(), "300", dir.resolve("res.txt").toString()});
        assertSame("hypertrain2", dir, f);
    }

    @Test
    void rouletteGeneticAlgorithmMatchesCpp(@TempDir Path dir) throws IOException {
        Path[] f = prepare(dir);
        HyperTrainP3.main(new String[]{f[0].toString(), f[1].toString(), "300", dir.resolve("res.txt").toString(), "10"});
        assertSame("hypertrainp3", dir, f);
    }

    private static Path[] prepare(Path dir) throws IOException {
        Path param = dir.resolve("p.txt");
        Path data = dir.resolve("data");
        Files.writeString(param, golden("param4-2-seed12345.txt"));
        Files.writeString(data, golden("data4parity"));
        return new Path[]{param, data};
    }

    private static void assertSame(String prog, Path dir, Path[] f) throws IOException {
        assertEquals(golden(prog + "-res.txt"), withoutRunInfo(Files.readString(dir.resolve("res.txt"))), prog + " results");
        assertEquals(golden(prog + "-organism.txt"), Files.readString(Path.of(f[0] + "-organism.txt")), prog + " organism");

        PrintStream old = System.out;
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        System.setOut(new PrintStream(out, true, StandardCharsets.UTF_8));
        try {
            HyperTest.main(new String[]{f[0].toString(), f[1].toString(), "1"});
        } finally {
            System.setOut(old);
        }
        assertEquals(golden(prog + "-hypertest.txt"), out.toString(StandardCharsets.UTF_8), prog + " hypertest output");
    }

    private static String withoutRunInfo(String text) {
        List<String> lines = text.lines().filter(l -> !l.startsWith("##")).collect(Collectors.toList());
        return String.join("\n", lines) + "\n";
    }

    private static String golden(String name) throws IOException {
        try (InputStream in = MatchesCppTest.class.getResourceAsStream("/golden/" + name)) {
            if (in == null) throw new IOException("missing golden file " + name);
            return new String(in.readAllBytes(), StandardCharsets.UTF_8);
        }
    }
}
