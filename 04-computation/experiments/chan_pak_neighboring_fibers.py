"""Small exact checks for the odd/dyadic Chan–Pak address argument."""
from collections import Counter


def reverse(x, k):
    return int(f"{x:0{k}b}"[::-1], 2)


def legal(k):
    return [x for x in range(1 << k) if not x & (x << 1)]


def test_energy():
    # Entry counts for terminal empty, full, and each of four mixed states.
    a, b, c = 1, 0, 0
    for k in range(1, 12):
        a, b, c = a + b + 4*c, a, a + c
        vectors = [(x, reverse(x, k)) for x in legal(k)]
        counts = Counter((x - y, r - s) for x, r in vectors for y, s in vectors)
        assert sum(v*v for v in counts.values()) == a + b + 4*c
    print("integer reversal energies through eleven bits agree")


def test_collision():
    cases = 0
    for d in range(1, 32, 2):
        ell = d.bit_length() - 1
        for j in range(8 - ell):
            w = 2 * (ell + j)
            if not w:
                continue
            n = d << j
            labels = Counter((x % n, reverse(x, w) % n) for x in legal(w))
            vec = [(x, reverse(x, ell)) for x in legal(ell)]
            diff = Counter(((x-y) % d, (r-s) % d) for x, r in vec for y, s in vec)
            assert sum(v*v for v in labels.values()) <= (
                len(legal(j))**2 * sum(v*v for v in diff.values())
            )
            cases += 1
    print("mixed collision bounds", cases)


def test_fibers():
    depths = []
    for n in range(2, 65):
        # A state combines the address, the last actual bit, and the possible
        # u values as a circular bit set. The last bit cannot be inferred
        # from the address when the modulus is odd.
        states = {(1, 1): 1}
        full = (1 << n) - 1
        for width in range(1, 81):
            fibers = [0]*n
            for (p, _), bits in states.items():
                fibers[p % n] |= bits
            if full in fibers:
                depths.append(width)
                break
            nxt = Counter()
            for (p, last), bits in states.items():
                nxt[(2*p % (2*n), 0)] |= bits
                if not last:
                    # At an even actual prefix the increment is -p/2.
                    # Modulo an even n store p modulo 2n from the outset.
                    r = p//2
                    nxt[((2*p+1) % (2*n), 1)] |= (bits >> r) | ((bits << (n-r)) & full)
            states = nxt
        else:
            raise AssertionError(n)
    print("common fibers for moduli 2 through 64, worst first width", max(depths))


if __name__ == "__main__":
    test_energy()
    test_collision()
    test_fibers()
