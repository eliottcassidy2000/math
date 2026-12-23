"""Finite-exact checks of the five-name torsion, chess flag and quarter-turn."""

from collections import Counter
from itertools import product
import tournament_lyndon_even_graph_primitives as lp


def check(value):
    if not value:
        raise ArithmeticError("failed lattice certificate")


def dot(row, v):
    return sum(x*y for x, y in zip(row, v))


def mul(A, v):
    return tuple(dot(row, v) for row in A)


def transpose(A):
    return [list(c) for c in zip(*A)]


def mm(A, B):
    return [list(mul(transpose(B), r)) for r in A]


def linear_rank(rows):
    pivots = {}
    for m in rows:
        while m:
            if m.bit_length() not in pivots:
                pivots[m.bit_length()] = m
                break
            m ^= pivots[m.bit_length()]
    return len(pivots)


def matrix():
    for n in range(1, 6):
        lp.CAN[n], graph = lp.catalog(n)
    ts = sorted(set(lp.CAN[5].values()))
    words = sorted(lp.word(t) for t in ts if lp.lyndon(lp.word(t)))
    check(words == [((1, 0), (1, 0), (3, 2)), ((1, 0), (4, 4))]
          + [((5, m),) for m in (8, 10, 12, 40, 41, 76)])
    cs = [58, 15, 29, 62, 63, 126, 221, 495]
    check(set(cs) == {g for g in graph if len(lp.components(5, lambda i, j:
                                      g & lp.bit(5, i, j))) == 1})
    check([g for g in cs if g.bit_count() % 2] == [62])
    p = Counter(lp.primitive(words[0]))
    p.subtract(lp.primitive(words[1]))
    check({m: v for (_, m), v in p.items() if v} == {2: 1, 11: -1, 9: 1, 4: -1})
    check(all(lp.CAN[5][m ^ 1023][1] == j for m, j in ((2, 11), (9, 4))))
    check([lp.stats((5, j))[0] for j in (2, 11, 9, 4)] == [3, 3, 5, 5])
    check([lp.stats((5, j)) for j in (8, 12)] == [(9, 1), (11, 1)])
    M = []
    for w in words:
        z = lp.primitive(w)
        row = [sum(a*sum(s*(-1)**((f & ~t[1]).bit_count()) for f, s in graph[g].items())
                   for t, a in z.items()) for g in cs]
        check(not any(x % 16 for x in row))
        M.append([x//16 for x in row])
    return M


def lattice():
    M = matrix()
    check([a-b for a, b in zip(*M[:2])] == [0, 0, 0, 4, 0, 0, 0, 0])
    Q = [r[:3]+r[4:] for r in M[:1]+M[2:]]
    d = tuple(r[3] for r in M[:1]+M[2:])
    check(mul(Q, (-1, 3, 0, -1, 0, -1, 1)) == d == (0, -6, -4, -8, -6, -6, -6))
    U = [[0, 1, 0, -1, 0, 0, 0],
         [0, 0, 0, 0, 0, 1, -1],
         [1, 0, 0, -1, 1, 1, 0],
         [-1, 3, -1, -1, 1, -1, -1],
         [1, 0, 0, 0, 0, 0, 0],
         [0, 1, 0, 0, 0, 0, 0],
         [0, 0, 0, 0, 1, 0, 0]]
    diag = [2, 2, 4, 8, 1, 1, 1]
    V = [[0, 0, 1, 0, 0, -1, 0],
         [0, 0, 1, 1, 1, -1, 0],
         [1, 0, 0, 0, 0, 0, 0],
         [0, 0, 1, 0, 0, 0, 0],
         [0, -1, -3, -3, 1, 0, 0],
         [1, -1, -2, -2, -1, 3, -1],
         [3, 0, 0, 0, -1, 3, 0]]
    check(mm(U, Q) == [[b*x for x in r] for b, r in zip(diag, V)])
    check(abs(lp.determinant(U)) == abs(lp.determinant(V)) == 1)
    check(abs(lp.determinant(M)) == 512 and abs(lp.determinant(Q)) == 128)
    h = tuple(((-a)//2) % b for a, b in zip(mul(U, d), diag))
    check(h == (1, 0, 2, 0, 0, 0, 0))

    def read(m):
        return (sum(m[:2]) % 2, sum(m[4:6]) % 2, sum(m[:4]) % 4, sum(m) % 8)

    H = [[1]*8]
    for step in (8, 4, 2):
        for a in range(0, 8, step):
            b, c = a+step//2, a+step
            H.append([int(a <= j < b)-int(b <= j < c) for j in range(8)])
    check(all(read(r) == (0, 0, 0, 0) for r in H))
    check(abs(lp.determinant(H)) == 128)
    check(len({read([i, 0, j, 0, k, 0, l, 0])
               for i, j, k, l in product(range(2), range(4), range(2), range(8))}) == 128)
    print("connected, residual and Haar indices", *[abs(lp.determinant(A)) for A in (M, Q, H)])


def chess():
    rows = [255 << (8*i) for i in range(8)]
    cols = [sum(1 << (8*i+j) for i in range(8)) for j in range(8)]

    def line(s, j):
        return sum(1 << (8*a+b) for a, b in product(range(8), repeat=2) if a+s*b == j)

    lines = rows+cols+[line(1, i) for i in range(15)]+[line(-1, j) for j in range(-7, 8)]
    table = {2: "s0 s1 d1 s5 s9 d-1 s13 s14",
             4: "s2 s3 d-2 s4 s10 s12 s11 d-3",
             8: "d7 d6 d5 d4 d-4 d-5 d-6 d-7"}
    basis, weights = [], []
    for a in range(1, 16):
        w = a & -a
        k = a//(2*w)
        z = (16//w)
        pairs = {(e, min(b, (-b) % w)) for e in range(2) for b in range(w) if e or b}
        check(all((a*z*b) % 16 == 0 for _, b in pairs))
        weights.append(len(pairs))
        for e, i in pairs:
            if not i:
                basis.append(rows[k] if w == 1 else sum(cols[w*k:w*k+w//2]))
            else:
                b = w*k+e*(w//2)+i-1
                entry = table[w].split()[b]
                mask = line(1 if entry[0] == "s" else -1, int(entry[1:]))
                check(any(mask & (1 << (8*j+b)) for j in range(k*w, k*w+w)))
                basis.append(mask)
    check(Counter(weights) == {1: 8, 3: 4, 5: 2, 9: 1})
    check(linear_rank(lines) == linear_rank(basis) == linear_rank(lines+basis) == len(basis) == 39)

    def knight(x, y):
        return (x//8-y//8)**2 + (x % 8-y % 8)**2 == 5

    ns = [sum(1 << j for j in range(64) if knight(8*x+y, j))
          for x, y in product(range(2, 6), repeat=2)]
    check(linear_rank(ns) == 16)
    check(all((x & y).bit_count() % 2 == 0 for x in ns for y in lines))
    ghost = sum(1 << i for i in (26, 19, 25, 16, 11, 2, 8, 1))
    check(all((g & y).bit_count() % 2 == 0 for y in lines for g in (ghost, ghost << 8)))
    check([(g & (2**32-1)).bit_count() for g in (ghost, ghost << 8)] == [8, 6])
    tour = [18, 8, 2, 17, 0, 10, 16, 1, 11, 21, 15, 5, 20, 14, 4, 19, 9, 3,
            13, 7, 22, 12, 6, 23, 38, 55, 61, 51, 57, 40, 25, 35, 29, 39, 54,
            60, 50, 56, 41, 24, 34, 44, 59, 49, 32, 26, 36, 30, 45, 28, 43, 53,
            63, 46, 31, 37, 47, 62, 52, 58, 48, 42, 27, 33]
    check(sorted(tour) == list(range(64)))
    check(all(knight(i, j) for i, j in zip(tour, tour[1:]+tour[:1])))
    print("sign weights, line, knight, remaining", sorted(Counter(weights).items()), 39, 16, 9)


def turn():
    def S(a):
        r, s, u, v, t = a
        return ((r+s) % 2, (s+t) % 2, (u+2*s) % 4, v, (t+2*s) % 4)

    def R(a):
        r, s, u, v, t = a
        return ((r+t) % 2, s, (u+2*t) % 4, v, -t % 4)

    full = list(product(*(range(m) for m in (2, 2, 4, 8, 4))))
    check(all(S(S(a)) == R(a) and R(R(a)) == a for a in full))
    check(sum(R(a) == a for a in full) == 256)
    names = list(product(range(2), repeat=5))
    q = lambda a: tuple(x % 2 for x in S(a))
    check(all(q(tuple(x % 2 for x in a)) == q(a) for a in full))
    fixed = [a for a in names if q(a) == a]
    pairs = [(a, q(a)) for a in names if q(q(a)) == a and a < q(a)]
    cycles = [(a, q(a), q(q(a)), q(q(q(a)))) for a in names
              if a < min(q(a), q(q(a)), q(q(q(a))))]
    check((len(cycles), len(pairs), len(fixed)) == (4, 4, 8))
    blocks = cycles + [pairs[0]+tuple(fixed[4:6]), pairs[1]+tuple(fixed[6:]),
                       pairs[2]+pairs[3], tuple(fixed[:4])]
    check(sorted(a for b in blocks for a in b) == names)
    check(all({q(a) for a in b} == set(b) for b in blocks))
    check(names[0] in blocks[-1])
    print("fixed and full, cycles", 256, 512, len(cycles), len(pairs), len(fixed))


if __name__ == "__main__":
    lattice()
    chess()
    turn()
