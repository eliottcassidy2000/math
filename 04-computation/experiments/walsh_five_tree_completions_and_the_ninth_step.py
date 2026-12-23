"""Tree-completion and torsion certificates, no external libraries."""
from itertools import product
from square_sum_fifteen_eight_nine_torsion import matrix
from tournament_lyndon_even_graph_primitives import determinant


def check(x):
    if not x:
        raise ArithmeticError("failed exact check")


def minor(m, rr, cc):
    return [[m[i][j] for j in cc] for i in rr]


def dot(m, x):
    return tuple(sum(a*b for a, b in zip(row, x)) for row in m)


def cross(m, n):
    cols = list(zip(*n))
    return [[sum(a*b for a, b in zip(row, col)) for col in cols] for row in m]


def adj(m):
    n = len(m)
    ids = [[j for j in range(n) if j != i] for i in range(n)]
    return [[(-1)**(i+j)*determinant(minor(m, ids[j], ids[i]))
             for j in range(n)] for i in range(n)]


def halve(m, r, c):
    a = minor(m, r, c)
    d = determinant(a)
    check(abs(d) == 1)
    ir = [i for i in range(len(m)) if i not in r]
    ic = [i for i in range(len(m)) if i not in c]
    x = cross(cross(minor(m, ir, c), adj(a)), minor(m, r, ic))
    y = minor(m, ir, ic)
    z = [[v-d*w for v, w in zip(u, t)] for u, t in zip(y, x)]
    check(all(v % 2 == 0 for row in z for v in row))
    return [[v//2 for v in row] for row in z]


def add(x, y):
    return tuple((a+b) % 8 for a, b in zip(x, y))


def scale(c, x):
    return tuple(c*a % 8 for a in x)


def binary(x):
    return ''.join(map(str, x))


def flag(m):
    check(determinant(m) == 512)
    a = halve(m, (0, 2, 3), (0, 1, 2))
    z = halve(a, (2, 3), (2, 3))
    check(z == [[-1, 0, 0], [0, 1, 1], [2, -1, 1]])
    check(determinant(z) == -2)
    print("first Schur complement / 2", a)
    print("second Schur complement / 2", z)
    check(sum(x % 2 for row in m for x in row) == 34)
    j = adj(m)
    check(all(v % 64 == 0 for row in j for v in row))
    r = [tuple(x//64 % 8 for x in row) for row in j]
    zero = (0,)*8
    # All graph classes and all column null vectors mod 8, with no coordinate choice.
    group = {zero: (0, 0)}
    for i, gen in enumerate(r):
        for x, (u, v) in list(group.items()):
            for t in range(8):
                key = add(x, scale(t, gen))
                val = ((u+t*(i == 3)) % 2, (v+t*(i in (0, 6))) % 2)
                check(group.setdefault(key, val) == val)
    check(len(group) == 512)
    dual = {zero}
    for col in zip(*r):
        dual = {add(x, scale(t, col)) for x in dual for t in range(8)}
    check(len(dual) == 512 and all(all(v % 8 == 0 for v in dot(m, x)) for x in dual))
    flags = [{tuple(x//d % 2 for x in v) for v in dual if all(x % d == 0 for x in v)}
             for d in (4, 2, 1)]
    words = {v[3:]: v[:3] for v in flags[0]}
    check(len(words) == 32 == len(flags[0]))
    for (a, b, c, d, e), t in words.items():
        check(t == (c^d, e, b^c^e))
    check({w[3:] for w in flags[1]} ==
          {w for w in words if (w[0]^w[1]^w[2]) == (w[3]^w[4]) == 0})
    check({w[3:] for w in flags[2]} == {(0,)*5, (0, 1, 1, 1, 1)})
    check(len({w[:3] for w in flags[1]}) == 8)
    check({binary(t) for w, t in words.items() if sum(w)==1} ==
          {'000','001','101','100','011'})
    check([r[1], r[3], r[6]] == [(1,6,7,7,3,1,3,3), (2,6,0,0,0,0,0,0), (1,6,7,7,3,1,7,7)])
    check([(x[6]-x[4])%8 for x in r] == [4,0,0,0,0,0,4,0])
    check([x%8 for x in dot(r,(0,2,3,2,4,3,3,3))] == [0,0,0,4,0,0,0,0])
    check(set(product(range(2),repeat=3)) - {t for w,t in words.items() if sum(w)==1}
          == {(0,1,0),(1,1,0),(1,1,1)})
    print("liftable characters", [len(w) for w in flags])
    g = add(r[6], scale(-1, r[1]))
    t = scale(2, r[3])
    check(g != zero != t and g != t and scale(2, g) == scale(2, t) == zero)
    check(group[g] == (0, 1) and group[t] == (0, 0))

    def quarter(x):
        u, v = group[x]
        return add(add(x, scale(u, g)), scale(v, t))

    check(all(quarter(quarter(x)) == add(x, scale(group[x][0], t)) for x in group))
    check(sum(quarter(quarter(x)) == x for x in group) == 256)
    check(all(quarter(quarter(r[i])) == scale(-1 if i == 3 else 1, r[i]) for i in range(8)))
    check(len({add(scale(a, r[1]), scale(b, t)) for a in range(8) for b in range(2)}) == 16)
    for tag in product(range(2), repeat=3):
        block = {w for w in words if words[w] == tag}
        check(len(block) == 4)
        image = {(a^d^e, b, c, d, e) for a, b, c, d, e in block}
        check(image == block and sum(w[3]^w[4] for w in block) == 2)
    print("quarter on 512 elements, fixed by square 256, eight transpositions on 32")
    return r


def chess():
    words = list(product(range(2),repeat=5))
    images = set()
    for r, s in product(words, repeat=2):
        if (sum(r)+sum(s))%2:
            continue
        h = [i^j for i,j in zip(r,s)]
        k = h[3]^h[4]
        h[0] ^= k
        h[3] ^= k
        check(h[0]^h[1]^h[2] == h[3]^h[4] == 0)
        images.add((r,tuple(h),(0,k,k,k,k)))
    check(len(images) == 512 and sum(z[0][0] == 0 for z in images) == 256)
    print("line kernel modulo knight neighborhoods", len(images))


if __name__ == '__main__':
    _, m = matrix()
    flag(m)
    chess()
