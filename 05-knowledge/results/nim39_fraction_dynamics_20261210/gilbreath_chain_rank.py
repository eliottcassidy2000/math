"""Dyadic interpolation of sparse moving intervals. Standard library only."""
from collections import Counter
from itertools import product
from random import Random


def lucas(i, k):
    # Generalized binomial mod 2, valid also at negative i.
    return int(i & k == k)


def read(f, a, d):
    t = d
    bit = 0
    while True:
        bit ^= f[a+t]
        if not t:
            return bit
        t = (t-1) & d


def test(f, b, r, left, right):
    lo, hi = b-left, b+right
    w = [read(f, i, r+1) for i in range(lo, hi+1)]
    baseline = int(2*sum(w) > len(w))
    marks = {i+lo for i, v in enumerate(w) if v != baseline}
    base = b
    start = r
    # Anchor interpolation has degree at most r+1.
    terms = [(k, -b) for k in range(r+2) if read(f, b, k)]
    added = []
    charges = Counter()
    for j in range(max(left, right).bit_length()-1, -1, -1):
        D = 1 << j
        for side, length in [(1, right), (-1, left)]:
            if not (D & length):
                continue
            c = 0 if r > start else baseline
            errors = [read(f, b+side*i, r+1) ^ c for i in range(D+1)]
            J = r+D
            pieces = []
            for i, bit in enumerate(errors):
                if not bit:
                    continue
                if i == 0:
                    pieces.append((J+1, D-1))
                elif i == D:
                    pieces.append((J+1, 0))
                else:
                    pieces.append((J, D-1-i))
            for (k, offset), count in Counter(pieces).items():
                if count % 2 == 0:
                    continue
                shift = offset-b if side > 0 else k-1-(b+r+1+offset)
                terms.append((k, shift))
                added.append((j, k, shift))
                charges[j] += 1
            if side < 0:
                b -= D
            r += D
            for i in range(b, b+r+2):
                assert sum(lucas(i+a, k) for k, a in terms) % 2 == f[i]
    assert b == lo and b+r == hi+start
    K = len(marks)
    for j, count in charges.items():
        assert count <= (3 if j else 2)*K
    for h in range(1, max(left, right).bit_length()+1):
        B = 1 << h
        phases = {(k % B, a % B) for j, k, a in added if j >= h}
        sup = {(start % B, (-m-1) % B) for m in marks}
        sup |= {((start+1) % B, (-base-i) % B) for i in (0, 1)}
        assert phases <= sup
        assert sum(n for j, n in charges.items() if j < h)+len(phases) <= (3*h+2)*K
    return len(added)


def main():
    cases = pulses = 0
    for n in range(3, 10):
        for f in product((0, 1), repeat=n):
            for r in range(n-2):
                for b in range(n-r-1):
                    pulses += test(f, b, r, b, n-r-2-b)
                    cases += 1
    print("exhaustive cases / pulses", cases, pulses)
    rng = Random(187)
    large = 0
    for _ in range(2500):
        r, a = rng.randrange(30), rng.randrange(8)
        l, h = rng.randrange(95), rng.randrange(95)
        f = [rng.randrange(2) for i in range(a+l+h+r+2)]
        large += test(f, l+a, r, l, h)
    print("seeded cases / pulses", 2500, large)
    for early in [0, 50331648]:
        B = 16384
        price = 3*14+2
        print("discard through, minimum marks", early, (B-(early+1)//B+2*price-1)//(2*price))


if __name__ == "__main__":
    main()
