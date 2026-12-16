"""Physical lag and torus controls. Usage: python3 script.py bits"""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
from sys import argv


def check(ok):
    if not ok:
        raise AssertionError()


def submasks(n):
    i = n
    while True:
        yield i
        if not i:
            return
        i = (i-1) & n


def transport_test(bits):
    # Signed-site Rule 30 and an independent Rule 90 Green expansion.
    rows = [{0}]
    for n in range(256):
        row = rows[-1]
        rows.append({j for j in range(-n-1, n+2)
                     if (j-1 in row) ^ ((j in row) or (j+1 in row))})
    check(all(bits[t] == (0 in row) for t, row in enumerate(rows)))
    checks = 0
    for n in range(192):
        for h in range(1, 65):
            x = sum(2*i-h in rows[n] for i in submasks(h))
            for r in range(h):
                v = h-1-r
                row = rows[n+r]
                for i in submasks(v):
                    j = 2*i-v
                    x ^= (j in row and j+1 not in row)
            check(x % 2 == bits[n+h])
            checks += 1
    print("transport checks", checks)


def probe(bits, w, B, show=False):
    L = w*B
    # One row is a Python integer with one bit in each occupied byte.
    A = [int.from_bytes(bits[L+a:2*L+a:w], 'little') for a in range(2*w)]
    def dot2(a, b):
        return (B - 2*(A[a] ^ A[b]).bit_count())**2
    g = sum(sum(dot2(i, j) for j in range(i)) for i in range(w))*2+w*B*B
    inv = Fraction(g, L*L)
    if w <= 16:
        # Full four-index rectangle sum, independent of packed dot products.
        def cell(i, j):
            return 1-2*bits[L+i+w*j]
        direct = sum((sum(cell(i,j)*cell(i,k) for i in range(w)))**2
                     for j in range(B) for k in range(B))
        check(direct == g)
    limit = min(w, 128)
    U = [Fraction(sum(dot2(i, i+h) for i in range(w)), w*B*B) for h in range(limit)]
    Q = [Fraction(sum(dot2(i, (i+h) % w) for i in range(w)), w*B*B) for h in range(limit)]
    for h in range(limit):
        check(abs(U[h]-Q[h]) <= Fraction(h, w))
    if show:
        print("w, B, G, D", w, B, g, float(1/inv))
    def inspect(S, label):
        n = len(S)
        gaps = [abs(a-b) for a in S for b in S]
        e = sum(U[j] for j in gaps)/(n*n)
        q = sum(Q[j] for j in gaps)/(n*n)
        err = Fraction(sum(gaps), w*n*n)
        check(abs(e-q) <= err)
        check(inv <= q <= Fraction(w, n)*inv)
        check(inv <= e+err)
        if label == "interval":
            check(err == Fraction(n*n-1, 3*w*n))
        if show:
            print(label, n, "E, loss, 1/(E+loss)", e, err, float(1/(e+err)))
    for n in (2, 4, 8, 16, 32, 64, 128):
        if n <= limit:
            inspect(range(n), "interval")
    inspect([1 << j for j in range(limit.bit_length()-1)], "powers")
    return inv


def main():
    bits = Path(argv[1]).read_bytes()
    check(sha256(bits).hexdigest() ==
          '7bbb8f2bb6c33663514540767318cd01661960649ca74cf646b34aa0407ef435')
    transport_test(bits)
    for w in (2,4,8,16):
        for B in (2,4,8,16):
            L = w*B
            check(probe(bytes(len(bits[:3*L])), w, B) == 1)
            thue = bytes(i.bit_count() % 2 for i in range(3*L))
            check(probe(thue, w, B) == 1)
            if w == B:
                walsh = bytes(((t % w) & ((t // w) % B)).bit_count() % 2
                              for t in range(3*L))
                check(probe(walsh, w, B) == Fraction(1,w))
            probe(bits, w, B)
    probe(bits, 1024, 2048, True)


if __name__ == "__main__":
    main()
