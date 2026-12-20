"""Exact spatial recovery and the first invisible sign. Python 3.10+."""
from math import isqrt


def check(value):
    if not value:
        raise AssertionError("Pascal height check failed")


def mul(a, b, precision):
    c = 0
    while b:
        c ^= a << ((b & -b).bit_length() - 1)
        b &= b-1
    return c & ((1 << (precision+1))-1)


def series(x):
    # 1 + T times the binary polynomial of x-1 evaluated at 1+T.
    a = x-1
    v = 1
    while a:
        i = (a & -a).bit_length()-1
        j = i
        while True:
            v ^= 2 << j
            if not j:
                break
            j = (j-1) & i
        a &= a-1
    return v


def prime_control(n):
    k = 1 << n
    P = (1 << k)+1
    A = [0] + [series(x) for x in range(1, P)]
    h = [v >> 1 & 1 for v in A]
    reps = []
    seen = set()
    for x in range(1, P):
        check(h[x] == (x-1).bit_count()%2)
        check(A[2*x % P] == mul(3, A[x], k))
        if x not in seen:
            reps.append(x)
            seen.update(x*pow(2, i, P) % P for i in range(2*k))
    # Every unit, every point up to first mismatch.
    stabilizer = {u for u in range(1, P)
                  if all(h[x] == h[x*u % P] for x in reps)}
    check(stabilizer == {pow(4, i, P) for i in range(k)})
    labels = sorted({x % P for x in
                     (1, 2, 3, 5, 7, 9, 13, 17, 19, 23, 27, 31, 47, 71, 107,
                      161, 243, 319, 479, 719, 1079, 1619, 2429)} - {0})
    for parity in (0, 1):
        S = [x for x in reps if (pow(x, (P-1)//2, P) != 1) == parity]
        den = 1
        for x in S:
            den = mul(den, A[x], k)
        for t in labels:
            direct = sum(h[x] ^ h[t*t*x % P] for x in S) % 2
            check(direct == (pow(t, (P-1)//2, P) != 1))
            for j in range(n+1):
                D = 1 << j
                b = pow(t, 2*D, P)
                num = 1
                for x in S:
                    num = mul(num, A[b*x % P], D)
                check(num == mul(den, 1 ^ (direct << D), D))
                if j == 1:
                    local = count = 0
                    for x in S:
                        y = b*x % P
                        dx = h[x] ^ h[y]
                        count += dx
                        local ^= ((A[x] ^ A[y]) >> 2 & 1) ^ (dx & h[x])
                    check(count % 2 == 0 and local ^ ((count//2) % 2) == direct)
    print("prime control, labels, stabilizer", n, len(labels), len(stabilizer))


def first_loss():
    P = (1 << 32)+1
    p, q = 641, 6700417
    check(p*q == P)
    def generator(r):
        check(all(r % i for i in range(2, isqrt(r)+1)))
        check((r-1) % 256 == 128)
        u = next(i for i in range(2, r) if pow(i, (r-1)//2, r) == r-1)
        return pow(u, (r-1)//128, r)
    up, uq = generator(p), generator(q)
    ep = q*pow(q, -1, p) % P
    eq = (1-ep) % P
    states = { (ep*pow(up, a, p)+eq*pow(uq, b, q)) % P:
               (a%2) + 2*(b%2) for a in range(128) for b in range(128) }
    check(len(states) == 128**2)
    anchor = sum((pow(3, (r-1)//2, r) != 1) << i for i, r in enumerate((p, q)))
    check(anchor in (1, 2))
    # Detect all trivial observations via actual Pascal comparisons, using
    # as many sites as needed to isolate the proved invisible rotations.
    for j in range(6):
        D = 1 << j
        invisible = {pow(2, 2*D*i, P) for i in range(32//D)}
        candidates = set(states)
        mask = (1 << (D+1))-1
        for x in range(1, 129):
            ax = series(x)
            candidates = {u for u in candidates if not ((series(u*x % P)^ax) & mask)}
            if candidates == invisible:
                break
        check(candidates == invisible)
        for l in range(8):
            signs = {word for t, word in states.items()
                     if pow(t, 2 << l, P) in candidates}
            expected = {0} if l < j+1 else {0, 3} if l < 6 else set(range(4))
            check(signs == expected)
            check(bool(signs - {0, anchor}) == (l >= j+1))
        print("F5 spatial degree, last test site, first loss", D, x, j+1)


if __name__ == "__main__":
    for n in (2, 3, 4):
        prime_control(n)
    first_loss()
