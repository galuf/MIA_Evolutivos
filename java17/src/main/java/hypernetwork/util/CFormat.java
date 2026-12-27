package hypernetwork.util;

import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.time.LocalDateTime;
import java.time.format.DateTimeFormatter;
import java.util.Locale;

/**
 * Formats numbers the way C++ {@code std::ostream} does by default
 * (equivalent to printf "%g" with 6 significant digits), so that the
 * Java programs write exactly the same text files as the C++ originals.
 */
public final class CFormat {
    private CFormat() {
    }

    public static String g(double v) {
        return g(v, 6);
    }

    /** Same as {@code g} with the given number of significant digits (C++ {@code setprecision}). */
    public static String g(double v, int precision) {
        int p = Math.max(precision, 1);
        if (Double.isNaN(v)) return "nan";
        if (Double.isInfinite(v)) return v > 0 ? "inf" : "-inf";
        if (v == 0.0) return (1.0 / v < 0) ? "-0" : "0";
        // Exact decimal value of the double, rounded half-even like glibc's printf.
        BigDecimal bd = new BigDecimal(v).round(new MathContext(p, RoundingMode.HALF_EVEN));
        int exp = bd.precision() - bd.scale() - 1;
        if (exp < -4 || exp >= p) {
            String digits = bd.unscaledValue().abs().toString();
            String mant = digits.substring(0, 1) + (digits.length() > 1 ? "." + digits.substring(1) : "");
            int a = Math.abs(exp);
            return (bd.signum() < 0 ? "-" : "") + stripZeros(mant) + "e" + (exp < 0 ? "-" : "+") + (a < 10 ? "0" : "") + a;
        }
        return stripZeros(bd.setScale(Math.max(0, p - 1 - exp), RoundingMode.HALF_EVEN).toPlainString());
    }

    public static String g(float v) {
        return g((double) v);
    }

    /** Current local time in the layout of C {@code asctime}, without its final newline. */
    public static String asctime() {
        LocalDateTime t = LocalDateTime.now();
        return DateTimeFormatter.ofPattern("EEE MMM", Locale.ENGLISH).format(t)
                + String.format(Locale.ROOT, "%3d %02d:%02d:%02d %d", t.getDayOfMonth(), t.getHour(), t.getMinute(), t.getSecond(), t.getYear());
    }

    private static String stripZeros(String s) {
        if (s.indexOf('.') < 0) return s;
        int end = s.length();
        while (end > 0 && s.charAt(end - 1) == '0') end--;
        if (end > 0 && s.charAt(end - 1) == '.') end--;
        return s.substring(0, end);
    }
}
