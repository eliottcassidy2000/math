"""Check local branch folding by physical-edge mex, and the arithmetic census."""

from collections import Counter
from functools import cache, reduce
from math import gcd, isqrt, prod
from operator import xor


def children(x, p):
    if x in (0, p):
        return {2, p}
    inv = pow(x, -1, p)
    return {(2 - inv) % p, (2 + inv) % p, (2 + x) % p}


def leg_swap(x, p):
    if x == p:
        return 1
    if x == 1:
        return p
    return (x + 1) * pow(x - 1, -1, p) % p


def physical_mex(x, p):
    """Build each actual rooted edge once; enumerate physical cuts by mex."""
    removals = []

    def build(root, height):
        if height:
            for child in sorted(children(root, p)):
                start = len(removals)
                removals.append(0)
                build(child, height - 1)
                removals[start] = (1 << len(removals)) - (1 << start)

    build(x, 2)

    @cache
    def value(mask):
        opts = {value(mask & ~removed) for edge, removed in enumerate(removals)
                if mask & (1 << edge)}
        m = 0
        while m in opts:
            m += 1
        return m

    return value((1 << len(removals)) - 1)


def integer_det(rows):
    """Fraction-free Bareiss elimination with row permutations."""
    a = [list(row) for row in rows]
    sign = prev = 1
    for col in range(len(a) - 1):
        pivot = next((r for r in range(col, len(a)) if a[r][col]), None)
        if pivot is None:
            return 0
        if pivot != col:
            a[col], a[pivot] = a[pivot], a[col]
            sign *= -1
        for i in range(col + 1, len(a)):
            for j in range(col + 1, len(a)):
                num = a[col][col] * a[i][j] - a[i][col] * a[col][j]
                assert num % prev == 0
                a[i][j] = num // prev
        prev = a[col][col]
    return sign * a[-1][-1]


def resultant(f, g):
    """Sylvester rows for polynomials ordered by descending degree."""
    m, n = len(f) - 1, len(g) - 1
    rows = [[0] * i + f + [0] * (n - 1 - i) for i in range(n)]
    rows += [[0] * i + g + [0] * (m - 1 - i) for i in range(m)]
    return integer_det(rows)


def arithmetic():
    factors = [[1, 2], [1, 3], [4, 0, -1], [9, 0, -1],
               [1, 4, 5], [5, 4, 1], [5, -4, 1]]
    disc = 1
    for i, f in enumerate(factors):
        if len(f) == 3:
            a, b, c = f
            disc *= b * b - 4 * a * c
        disc *= prod(resultant(f, g) ** 2 for g in factors[:i])
    assert disc == -(2**76 * 3**8 * 5**16 * 7**4 * 13**8 * 17**8 * 29**8)
    intersections = prod(resultant(f, [1, 0, 0, 0, -1, 0]) for f in factors)
    assert abs(intersections) == 2**34 * 3**4 * 5**10


def census(p):
    neighbors = [children(x, p) for x in range(p + 1)]
    J = [leg_swap(x, p) for x in range(p + 1)]
    assert all({J[y] for y in ys} == neighbors[J[x]] for x, ys in enumerate(neighbors))
    g = [0] * (p + 1)
    fixed = [x for x in range(p) if (x * x - 2 * x - 1) % p == 0]
    imaginary = [x for x in range(p) if (x * x + 1) % p == 0]
    for depth in range(1, 7):
        g = [reduce(xor, (1 + g[y] for y in ys)) for ys in neighbors]
        assert all(g[x] == 0 for x in imaginary) and all(g[x] == depth for x in fixed)
        if p in (3, 5):
            assert all(v == 0 for v in g)
        if depth == 2:
            counts = Counter(g)
            expected = [p + 1, 0, 0, 0]
            if p > 5:
                n1 = 2 if p == 7 else 4 if p in (13, 17, 29) else 12 if imaginary else 6
                expected = [len(imaginary), n1, p - 3 - len(imaginary) - n1, 4]
            assert [counts[i] for i in range(4)] == expected
            if p < 32:
                assert g == [physical_mex(x, p) for x in range(p + 1)]
        if p == 23:
            assert all(g[x] == depth for x in (6, 7, 9, 16, 18, 19))
    if p == 23:
        groups = [{0, 1, 22, p}, {2, 3}, {4, 5, 10, 13, 14, 17},
                  {6, 7, 9, 16, 18, 19}, {8, 11, 12, 15, 20, 21}]
        patterns = [(0, 1), (2, 2, 2), (3, 3, 4), (3, 4, 4), (0, 2, 2)]
        for group, expected in zip(groups, patterns):
            for x in group:
                classes = [i for i, s in enumerate(groups) for y in neighbors[x] if y in s]
                assert tuple(classes) == expected


def stable_spectrum():
    for p in (1_000_000_007, 1_000_000_009):
        assert all(p % q for q in range(2, isqrt(p) + 1))
        assert p > 4 * 3**16
        seed = {0, 1, p - 1, p}
        split = p % 4 == 1
        if split:
            q = next(q for q in range(2, p) if pow(q, (p-1)//2, p) == p - 1)
            i = pow(q, (p - 1) // 4, p)
            assert i * i % p == p - 1
            seed.update((i, p - i))
        exceptional = {}
        core = [0]
        for h in range(1, 6):
            candidates = set(seed)
            for y in exceptional:
                if y == p:
                    candidates.update((0, p))
                elif y == 2:
                    candidates.update((0, p))
                else:
                    t = (y - 2) % p
                    v = pow(t, -1, p)
                    candidates.update((t, v, p - v))
            current = {}
            for x in candidates:
                g = reduce(xor, (1 + exceptional.get(y, h - 1) for y in children(x, p)))
                if g != h:
                    current[x] = g
            core.append(h ^ (1 + core[-1]))
            expected = Counter({core[h]: 4})
            for d in range(1, h):
                expected[d + core[h-d]] += 2 * 3 ** d
            if split:
                for d in range(h):
                    expected[d] += 2 * 3 ** d
            assert Counter(current.values()) == expected
            if h >= 2:
                assert sum(v > h for v in current.values()) == 3**(h-1)+1
                below = 5*3**(h-1)-1 if split else 2*3**(h-1)
                assert sum(v < h for v in current.values()) == below
            exceptional = current


def ordered_registers():
    from itertools import permutations

    def check(hmap, kmap):
        modulus = len(hmap)
        arcs = set()
        for u in range(modulus):
            g = u
            for j in range(1,modulus+1):
                following = hmap[j % modulus] ^ kmap[g]
                assert (g, following) not in arcs
                arcs.add((g, following))
                g = following
            assert g == u
        assert len(arcs) == modulus ** 2

    perms = [f for f in permutations(range(4)) if all(f[x^2] == f[x]^2 for x in range(4))]
    for hmap in perms:
        for kmap in perms:
            check(hmap, kmap)
    for bits in range(3,9):
        m = 1 << bits
        maps = ([x for x in range(m)], [(x+1) % m for x in range(m)],
                [((3*x-1)*pow(5,-1,m)) % m for x in range(m)],
                [(x ^ ((x*x)<<1)) % m for x in range(m)])
        for f,k in ((0,0),(0,1),(2,3),(3,2)):
            check(maps[f],maps[k])
    assert [((j+1)%8)^j for j in range(8)] == [1,3,1,7,1,3,1,7]


def fermat_register_clock():
    factors = (3,5,17,257,65537,641,6700417)
    assert all(all(p % k for k in range(2,isqrt(p)+1)) for p in factors)
    assert prod(factors[:5]) == 2**32-1
    assert prod(factors[5:]) == 2**32+1
    for j,p in enumerate(factors[:5],1):
        assert pow(2,2**(j-1),p) == p-1 and pow(2,32,p*p) != 1
    for p in (3,5,7,11,13,17,19,23,31,37):
        for exponent in (1,2,4,8,16,32,64):
            scale = pow(2,exponent,p)
            act = lambda x: p if x==p else (x*scale)%p
            covariant = all({act(x) for x in children(y,p)} == children(act(y),p)
                            for y in range(p+1))
            assert covariant == (scale == 1)

    from itertools import product
    for p in (3,5,7):
        autos = []
        size = 0
        for a,b,c,d in product(range(p),repeat=4):
            if (a*d-b*c)%p == 0 or next(v for v in (a,b,c,d) if v) != 1:
                continue
            size += 1
            def image(x):
                num,den = (a,c) if x == p else ((a*x+b)%p,(c*x+d)%p)
                return (num*pow(den,-1,p))%p if den else p
            if all({image(y) for y in children(x,p)} == children(image(x),p)
                   for x in range(p+1)):
                autos.append((a,b,c,d))
        assert size == p*(p*p-1)
        assert set(autos) == {(1,0,0,1),(1,1,1,p-1)}

    def digit_add(x,y,p):
        result,power = 0,1
        while x or y:
            result += ((x%p+y%p)%p)*power
            x,y,power = x//p,y//p,power*p
        return result

    for p,level in ((3,3),(5,2),(7,2)):
        for depth in range(1,level+1):
            m = p**depth
            for slope in (1,p+1,2,p-1):
                fixed = []
                for start in range(m):
                    g = start
                    for j in range(1,m+1):
                        phase = (2*j+p*j*j)%m
                        g = digit_add((slope*g+1)%m,phase,p)
                    fixed.append(g == start)
                if slope%p == 1:
                    assert all(fixed)
                elif depth == 1:
                    assert not all(fixed)
    print("five singleton dyadic births; prime-square separation and odd-prime register cycles")


def signed_clock_levels():
    def prime_divisors(n):
        factors = []
        d = 2
        while d*d <= n:
            if n%d == 0:
                factors.append(d)
                while n%d == 0:
                    n //= d
            d += 1
        return factors + ([n] if n > 1 else [])

    returns = {1:[], 2:[3], 3:[7], 5:[31], 6:[], 12:[13], 18:[19], 36:[37,109]}
    for e,expected in returns.items():
        first = [p for p in prime_divisors(2**e-1)
                 if all(pow(2,e//r,p) != 1 for r in prime_divisors(e))]
        assert first == expected
    assert 3**3-2**3 == 19 and 2**6-3 == 61
    assert gcd(2**9+1,3**9+1) == 19
    for p,phase,dyadic_order,triple_order in ((19,13,18,18),(61,6,60,10)):
        assert pow(2,phase,p) == 3
        for m,k in ((2,dyadic_order),(3,triple_order)):
            assert pow(m,k,p) == 1
            assert all(pow(m,k//r,p) != 1 for r in prime_divisors(k))
        for c in (-1,1):
            assert all((2*(3*x+c)+c)%p == (3*(2*x+c))%p for x in range(p))
    assert 3*19-1 == sum(len(children(x,61)) == 3 for x in range(62)) == 56
    assert sum(len(children(x,59)) == 3 for x in range(60)) == 56
    for b in range(2,50):
        a = b+1
        cubic, sixth = a**3-b**3, b**6-a
        difference = sixth-5-(a*cubic-1)
        assert difference == (b-2)*(b**5+2*b**4+4*b**3+5*b**2+4*b+3)
    print("signed affine clocks at 19 and 61; 56 full forks; first dyadic returns through length 36")


def prime_label_cubes():
    from itertools import combinations, product

    # Ring elements are a+b*phi, with phi^2=phi+1.
    def times(x,y):
        a,b=x; c,d=y
        return a*c+b*d, a*d+b*c+b*d

    def opposite(v):
        return tuple((-a,-b) for a,b in v)

    def dot(v,w):
        products = [times(a,b) for a,b in zip(v,w)]
        return tuple(map(sum,zip(*products)))

    vertices = {tuple((a,0) for a in v) for v in product((-1,1),repeat=3)}
    for a,b in product((-1,1),repeat=2):
        v = ((0,0),(-a,a),(0,b))
        for j in range(3):
            vertices.add(v[j:]+v[:j])
    assert len(vertices)==20
    assert sum(dot(v,w)==(-1,2) for v,w in combinations(vertices,2))==30
    axes=sorted({min(v,opposite(v)) for v in vertices})
    pairs=list(combinations(range(10),2))
    distances = {ab: times(dot(axes[ab[0]],axes[ab[1]]),dot(axes[ab[0]],axes[ab[1]]))
                 for ab in pairs}
    assert Counter(distances.values())=={(5,0):15,(1,0):30}
    cubes=[c for c in combinations(range(10),4)
           if all(distances[e]==(1,0) for e in combinations(c,2))]
    labels=[frozenset(i for i,c in enumerate(cubes) if v in c) for v in range(10)]
    assert len(cubes)==5 and len(set(labels))==10 and all(len(w)==2 for w in labels)
    assert all((distances[a,b]==(5,0))==(not labels[a]&labels[b]) for a,b in pairs)
    print("ten dodecahedral axes, five maximal independent cubes, Petersen by label disjointness")


def collision_clock():
    # H(n) is computed from its binary digits, independently of the game clock.
    def tally(n):
        total = 0
        prefix = 0
        for bit in bin(n)[2:]:
            digit = int(bit)
            total, prefix = 2*total + prefix + digit, 2*prefix + digit
        return total

    raw = 0
    for height in range(1,65536):
        raw = height ^ (raw + 1)
        if height % 16 == 15:
            n = (height + 1) // 16
            assert raw + 1 == 64 * tally(n)
            if not ((height + 1) & height):
                r = (height + 1).bit_length() - 1
                assert raw == (2*r-4)*(height+1)-1
    assert tally(15) + 7 == 39 and 64*tally(15)-1 == 2047
    print("collision-parent valuation clock through height 65535; H(15)+7=39")


if __name__ == "__main__":
    collision_clock()
    ordered_registers()
    fermat_register_clock()
    signed_clock_levels()
    prime_label_cubes()
    arithmetic()
    stable_spectrum()
    primes = [p for p in range(3, 312, 2) if all(p % q for q in range(2, isqrt(p) + 1))]
    for level in primes + [65537]:
        census(level)
    print("discriminant and resultant exact; depth-two census through p=311 and at 65537;")
    print("physical-edge mex through p=31; protected pairs through depth 6; level-23 partition verified")
    print("all stable multiplicities through depth 5 at split and inert primes above one billion")
