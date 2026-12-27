package hypernetwork;

public class CRan32 {
    private static final long M1 = 2147483563L;
    private static final long A1 = 40014L;
    private static final long Q1 = M1 / A1;
    private static final long R1 = M1 % A1;

    private static final long M2 = 2147483399L;
    private static final long A2 = 40692L;
    private static final long Q2 = M2 / A2;
    private static final long R2 = M2 % A2;

    private long seed1;
    private long seed2;
    private long curr;

    public CRan32(long s1, long s2) {
        reset(s1, s2);
    }

    public void reset(long s1, long s2) {
        seed1 = s1;
        if (seed1 < 1) {
            seed1 = 1;
        } else if (seed1 >= M1) {
            seed1 = M1 - 1;
        }

        seed2 = s2;
        if (seed2 < 1) {
            seed2 = 1;
        } else if (seed2 >= M2) {
            seed2 = M2 - 1;
        }

        curr = seed1 - seed2;
        if (curr < 1) {
            curr += M1 - 1;
        }
    }

    public long curr() {
        return curr;
    }

    public long step() {
        return next();
    }

    public long next() {
        long k;

        k = seed1 / Q1;
        seed1 = A1 * (seed1 - k * Q1) - k * R1;
        if (seed1 < 0) {
            seed1 += M1;
        }

        k = seed2 / Q2;
        seed2 = A2 * (seed2 - k * Q2) - k * R2;
        if (seed2 < 0) {
            seed2 += M2;
        }

        curr = seed1 - seed2;
        if (curr < 1) {
            curr += M1 - 1;
        }

        return curr;
    }

    public long curr(long n) {
        return curr() % n;
    }

    public long next(long n) {
        return next() % n;
    }

    public long curr(long lo, long hi) {
        return lo + (curr() % (hi - lo + 1));
    }

    public long next(long lo, long hi) {
        return lo + (next() % (hi - lo + 1));
    }
}
