"""Small block certificates for the paired centered sieve. No external packages."""
from itertools import product
from math import gcd, isqrt

from chan_pak_prescribed_answer import counts, join, read_code, strong
from chan_pak_centered_comparison import check


def transitive(n):
    return [(1 << n) - (2 << i) for i in range(n)]


def append(a, b):
    return [x | (((1 << len(b))-1) << len(a)) for x in a] + [
        x << len(a) for x in b]


def validate():
    A, D = 2629, 662336
    codes = [
        (7, 77, 1048, "111101110111111110111"),
        (8, 239, 4424, "1110001111111111011111111100"),
        (9, 2629, 41396, "111000111111001111110111101101111101"),
    ]
    blocks = {}
    for n, g, f, s in codes:
        check(len(s) == n*(n-1)//2, "length")
        board = read_code(n, s)
        check(strong(board) and counts(board)[:2] == (g, f), s)
        blocks[g] = board
    blocks[1] = transitive(4)
    check(counts(blocks[1])[:2] == (1, 16), "chain")
    check(77*239 == 7*A and 1048*4424 == 7*D == 7*16*41396,
          "sevenfold")
    check(gcd(A, 2*D) == 1 and A == 11*239 and D == 64*79*131, "support")
    prime = A+2*D*16
    check(all(prime % i for i in range(2, isqrt(prime)+1)), "prime")
    for c, left, right in [(1, 1, A), (7, 77, 239)]:
        matches = set()
        for j in range(5):
            values, boards = [], []
            for k, t in [(j, left), (4-j, right)]:
                board = append(transitive(k+1), blocks[t])
                boards.append((board, 0))
                h, f, u = counts(board)
                check(h == t and u[0] == 2**k*counts(blocks[t])[1]
                      and gcd(h, f) == gcd(h, u[0]) == 1, (k, t))
                values.extend((h, u[0]))
            h, u, b, v = values
            check(h*b+2*u*v == c*prime and strong(join(*boards)), values)
            matches.add(tuple(values))
        check(len(matches) == 5, c)
        print(c*prime, "ordered port pairs", len(matches))
    for l in (3, 5, 7, 11, 13, 17, 19, 23, 37, 61, 79, 131, 239):
        check((A*(1+(l == 37))+2*D) % l, ("fixed place", l))
    for l in (3, 5, 7, 11, 13):
        for a, d in product(range(l), repeat=2):
            if a or d:
                surviving = sum(h and (a*h+d*u) % l != 0
                                for h, u in product(range(l), repeat=2))
                check(surviving >= (l-1)**2, "local lower bound")
    print("scaled blocks, endpoint tests and local lines OK")


if __name__ == "__main__":
    validate()
