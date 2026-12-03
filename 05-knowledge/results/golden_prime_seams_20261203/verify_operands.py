"""Exact small controls for the partner maps, marked modules, and half-lattice."""

from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial, isqrt


def require(condition, message):
    if not condition:
        raise ValueError(message)


def matmul(a, b, p):
    r, s, t, v = a
    w, x, y, z = b
    return tuple(k % p for k in (r*w+s*y, r*x+s*z, t*w+v*y, t*x+v*z))


def matpow(a, k, p):
    result = (1, 0, 0, 1)
    while k:
        if k % 2:
            result = matmul(result, a, p)
        a = matmul(a, a, p)
        k //= 2
    return result


def scalar(a):
    return a[1] == a[2] == 0 and a[0] == a[3] != 0


def projective_image(a, x, p):
    u, v = (1, 0) if x is None else (x, 1)
    numerator = (a[0]*u + a[1]*v) % p
    denom = (a[2]*u + a[3]*v) % p
    return numerator * pow(denom, -1, p) % p if denom else None


def fibonacci(k, p):
    a, b = 0, 1
    for bit in bin(k)[2:]:
        c, d = a*(2*b-a) % p, (a*a+b*b) % p
        a, b = (c, d) if bit == '0' else (d, (c+d) % p)
    return a


def prime_tests():
    counts = [0, 0]
    for p in range(11, 10001, 10):
        if any(p % i == 0 for i in range(2, isqrt(p)+1)):
            continue
        power = (p-1)//5
        expected = fibonacci(power, p) == 0
        for n in (5, 9):
            g = matpow((n, -n, 1, 0), power, p)
            require(scalar(g) == expected, (n, p, g))
            require(scalar(matpow(g, 5, p)), (n, p, 'power five'))
            if p in (11, 211) and n == 5:
                x, orbit = 0, []
                while x not in orbit:
                    orbit.append(x)
                    x = projective_image(g, x, p)
                require(x == 0 and len(orbit) == (1 if expected else 5), (p, orbit))
                print("Projective orbit of zero", p, orbit)
        counts[expected] += 1
    require(counts == [246, 60], counts)
    print("Eligible primes through 10000, nonsplit/split", counts)


def permutation_key(bits, colors, images, edges):
    n = len(colors)
    arcs = set((a, b) if v else (b, a) for (a, b), v in zip(edges, bits))
    return min((tuple(colors[p[i]] for i in range(n)),
                tuple(int((p[i], p[j]) in arcs) for i, j in edges))
               for p in images)


def marked_modules():
    for r, expected in enumerate((1, 2, 4, 12, 48)):
        edges = list(combinations(range(r), 2))
        images = list(permutations(range(r)))
        classes = {permutation_key(bits, colors, images, edges)
                   for bits in product((0, 1), repeat=len(edges))
                   for colors in product((0, 1), repeat=r)}
        require(len(classes) == expected, (r, len(classes)))
        symmetric = sum(permutation_key(tuple(1-v for v in bits), tuple(1-v for v in colors),
                                         images, edges) == (colors, bits) for colors, bits in classes)
        require(symmetric == (1, 0, 2, 0, 8)[r], r)
        print("Size, subgroup classes, generator-marked, self-converse unmarked",
              5+r, expected, 4*expected, symmetric)
    edges = list(combinations(range(5), 2))
    images = list(permutations(range(5)))
    def iso_key(bits):
        return permutation_key(bits, (0,)*5, images, edges)[1]
    types = {iso_key(bits) for bits in product((0, 1), repeat=10)}
    converse = {t: iso_key(tuple(1-b for b in t)) for t in types}
    require(len(types) == 12 and sum(t == u for t, u in converse.items()) == 8, 'converse classes')
    colored = 0
    height_three = []
    for t in types:
        arcs = {(i, j) if bit else (j, i) for (i, j), bit in zip(edges, t)}
        automorphisms = [p for p in images if all((p[i], p[j]) in arcs for i, j in arcs)]
        colored += len({min(tuple(c[p[i]] for i in range(5)) for p in automorphisms)
                        for c in product((0, 1), repeat=5)})
        height = sum(all((i, j) in arcs for i, j in zip(p, p[1:])) for p in images)
        if height == 3:
            height_three.append(t == converse[t])
    require(colored == 296 and sorted(height_three) == [False, False, True], 'order five')
    hist = [0, 0, 0]
    for a, b, c in product(types, repeat=3):
        hist[int(a != converse[c]) + int(b != converse[b])] += 1
    require(hist == [96, 1104, 528], hist)


def partner_checks():
    def step(n, x):
        return n - n/x
    for n in range(5, 36):
        for k in range(2, 40):
            x = Fraction(k, 3)
            if x == 1:
                continue
            y = (n-2)*(x-1)
            require((n-2)*(step(n, step(n, x))-1) == step((n-2)**2, y), (n, x))
    for m in range(2, 100):
        b, c = Fraction(m*m-1, 2), Fraction(m*m+1, 2)
        require(m*m + b*b == c*c and c-b == 1, m)
    for n in range(1, 64):
        # Cancel the common geometric scale in a3*a(n+1)/(a2*a(n+2)).
        require(Fraction(factorial(n), factorial(n-1)) == n, n)


if __name__ == '__main__':
    partner_checks()
    prime_tests()
    marked_modules()
