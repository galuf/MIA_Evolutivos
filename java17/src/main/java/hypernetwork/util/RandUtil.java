package hypernetwork.util;

import hypernetwork.CRan32;

public final class RandUtil {
    private RandUtil() {}

    public static String randString(int size, CRan32 rnd) {
        StringBuilder sb = new StringBuilder(size);
        for (int i = 0; i < size; i++) {
            long value = rnd.next(0, 99999);
            sb.append(value >= 50000 ? '0' : '1');
        }
        return sb.toString();
    }
}
