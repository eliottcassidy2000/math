"""Check the exact-zero census and collision identity with independent subset counts."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import gcd
from chan_pak_prescribed_answer import counts, strong, join
from chan_pak_prescribed_partner_density import binary, height, prime, transpose
from chan_pak_independent_questions import apex


def profile(v):
    f = 2 << (v-1).bit_length()
    a = b = s = t = prev = 0
    for j, w in enumerate(binary(v)):
        if not w:
            b += a+prev
            f += (s+t) << ((v-1).bit_length()-j)
        a, prev, s, t = 2*a+w, w, 3*s+(w << j), t+(w << j)
    return b+1, f


def crosscheck():
    ports = {}
    for v in range(3, 1024, 2):
        w = binary(v)
        board = list(transpose(apex(w)))
        h, f, u = counts(board)
        assert strong(board) and u[-1] == v
        assert (h, f) == profile(v) and h == height(w)
        if gcd(h, f) == gcd(h, v) == 1:
            ports[h, v] = board, len(board)-1
    index = Counter()
    for (h, u), (b, v) in product(ports, repeat=2):
        n = h*b+2*u*v
        if u >= v or 2*h < u:
            continue
        assert h == n * pow(b, -1, 2*v) % (2*v)
        assert u == (n-h*b)//(2*v)
        lane = 1 if n % 7 else 7
        assert (lane == 7) == ((b*h + 2*u*v) % 7 == 0)
        if prime(n//lane) and n//lane >= 23:
            index[lane, n, v] += 1
    assert max(index.values()) == 1
    print("Directly certified right words", len(ports), "prime-lane incidences", len(index))
    for (h, u), (b, v) in product(list(ports)[:6], repeat=2):
        board = join(ports[h, u], ports[b, v])
        assert strong(board) and counts(board)[0] == h*b+2*u*v


def rev(x, w):
    return int(format(x, "0%db" % w)[::-1], 2)


def correction(x):
    total = 0
    while x:
        x, bit = divmod(x, 2)
        total += bit*(x+(x & 1))
    return total


def collisions(n=16):
    lines = 0
    for h, u in [(1, 1), (5, 7), (11, 13), (17, 19), (97, 115)]:
        groups = defaultdict(list)
        for x in range(1 << (n-1), 1 << n, 2):
            b = profile(x+1)[0]
            assert b == 1+x-correction(x)
            groups[h*b+2*u*(x+1)].append(x)
        for group in groups.values():
            for x, y in combinations(group, 2):
                t = n-(x ^ y).bit_length()
                s = ((x ^ y) & -(x ^ y)).bit_length()-1
                w = n-t-s
                a = x >> (w+s)
                z = x % (1 << s)
                i, j = [(v >> s) % (1 << w) for v in (x, y)]
                d, e = i-j, rev(i, w)-rev(j, w)
                assert d % 2 and e % 2 and d % h == 0
                c = (h+2*u)*(1 << s)-h*rev(z, s)
                def residual(b):
                    return (correction(b)+(a & 1)*(b >> (w-1))
                            + (b & 1)*(z >> (s-1)))
                assert c*d-h*a*e == h*(residual(i)-residual(j))
                lines += 1
    print("Off-diagonal collision pairs", lines)


if __name__ == "__main__":
    crosscheck()
    collisions()
