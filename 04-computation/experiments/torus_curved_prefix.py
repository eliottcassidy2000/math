"""Finite checks for torus-curved-prefix.md, using only register calculus.

The prime certificates require PARI/GP. Run from the repository root.
"""
from fractions import Fraction as F
from functools import reduce
from itertools import product
from math import gcd
from torus_exterior_hits import C, FULL, K, M, Q, certify, exact, join, port, word
import torus_full_digits as digits


RAW = [join(C, word(8, 15)), join(word(8, 234), FULL)]
WRAP = [reduce(join, (word(1, 0), raw, word(1, 0))) for raw in RAW]


def exponent_checks():
    # Bound log_65(f) by rational intervals using exact integer powers.
    for f, denom, lo, hi in [(999424, 128, 180, 181),
                              (999424, 1024, 22, 23),
                              (976 << 114, 1024, 191, 192)]:
        assert 65**(10000+denom*lo) < f**10000 < 65**(10000+denom*hi)
        eta = F(1, 4)+F(2, denom)
        tau = F(9, 8)
        assert F(lo, 10000) > F(1, 1000)
        assert 4*eta < tau-2*F(hi, 10000)
        assert tau-F(hi, 10000)-eta > F(84, 100)
    print("strict curvature and counting budgets verified")


def moving_classes():
    # Exact scaled reciprocal model. Test (1) against direct enumeration
    # between the exact endpoints, with a mesh wider than the interval.
    n, mesh = 16, 45001
    X = 2**n
    p = mesh*2**13+73
    def v(j, u):
        return F(p*10*X, 40*X+3*(10*j+u))
    hits = accepted = frozen = 0
    for z in range(X//2, X):
        if z % 13 != 3:
            continue
        j = X-1-int(f'{z:016b}'[::-1], 2)
        assert j % 2 == 0
        offset = (71+1079*((z-3)//13)) % mesh
        left, center, right = (v(j, u) for u in (6, 5, 4))
        assert left < center < right and right-left < mesh
        candidate = offset+mesh*(1+(left-offset)//mesh)
        in_interval = candidate < right
        u = (center-offset) % mesh
        success = min(u, mesh-u) < min(center-left, right-center)
        assert not success or in_interval
        hits += in_interval
        accepted += success
        if not in_interval:
            frozen += 1
    assert hits >= accepted > 0 and frozen > 0
    print("reciprocal model, hits / inner test / misses", hits, accepted, frozen)


def offset(prefix, h, V, modulus):
    g, f, p, q, s, _, e = prefix
    assert s == 0 and g == modulus
    slope = p*pow(f, -1, modulus) % modulus
    return slope*V % modulus, -13*h*(e+slope*(g+q-f)) % modulus


def saturation():
    bad = reduce(join, (C, C, word(1, 1)))
    checks = []
    for rest in ([C], [C, C]):
        tail = reduce(join, rest)
        b, v = port(bad, tail)
        slope, diff = offset(bad, tail[0], v, 65**2)
        assert (b-slope) % 65**2 == diff
        checks.append(diff)
    assert checks == [845, 0]
    print("one and two tail factors after CC", *checks)
    depth = 5
    D = 65**depth
    tail = join(C, C)
    for last in (C, WRAP[0]):
        # All possible first and second binary choices at each of five sites.
        # Include a genuine boundary loss by placing C on each end.
        support = set()
        mask = set()
        for raw, *bank in product(range(2), repeat=depth):
            ws = [RAW[raw]]+[WRAP[i] for i in bank]
            prefix = reduce(join, [last]+ws+[C, word(1, 1)])
            b, v = port(prefix, tail)
            slope, diff = offset(prefix, tail[0], v, 65**(depth+2))
            assert diff == 0 and (b-slope) % 65**(depth+2) == 0
            support.add(b % 65**(depth+2))
            mask.add(v)
        assert len(mask) == 1 and gcd(v, 65) == 1
        assert all(len({h % prime**(depth+2) for h in support}) == 2**depth
                   for prime in [5, 13])
    print("binary sites and projected support at both primes", depth, len(support))

    table = digits.collect(digits.letters(), digits.Q0)
    compact = [(65, digits.F0, table[j][0][0], digits.Q0) for j in range(65)]
    cases = []
    for length in range(3):
        options = [[r[:4] for r in RAW], [r[:4] for r in WRAP]][:length]
        options += [compact]*(2-length)
        profiles = [digits.join(*pair) for pair in product(*options)]
        assert len({(g, f, q) for g, f, _, q in profiles}) == 1
        residues = {p*pow(f, -1, 65**2) % 65**2 for g, f, p, q in profiles}
        assert len(residues) == 2**length*65**(2-length)
        cases.append(len(residues))
    print("mixed two-digit support", *cases)



def corners(z, bits):
    # The first prefix has d binary sites and d full cores.
    # Use the whole prefix for (A), at modulus 65^(2d).
    d = len(bits)
    head = reduce(join, [word(76, z), RAW[int(bits[0])]]
                  +[WRAP[int(j)] for j in bits[1:]]+[FULL]*d+[word(1, 1)])
    s, modulus = 7*M, 65**(2*d)
    assert head[0] == modulus
    values = []
    for i, j in product(range(2), repeat=2):
        tail = reduce(join, [word(76, 37885306088706108715710), RAW[i],
                            word(38, 137453989856), RAW[j], word(42, 2199076275974)])
        b, V = port(head, tail)
        slope, intercept = offset(head, tail[0], V, modulus)
        assert (b-slope-intercept) % modulus == 0
        assert intercept == 0 and (b-slope) % modulus == 0
        assert (b % s, V % s) == (1, 1)
        assert gcd(V, 65) == 1
        values.append((b, V))
    assert len({v for _, v in values}) == 1
    lo, b, hi, top = [r for r, _ in values]
    assert lo < b < hi < top and b+hi == lo+top
    assert 576*(b-lo) < hi-lo
    assert b % K == 1 and V % 27 == 2 and gcd(b, V) == 1
    assert all((r-b) % (2*s*modulus) == 0 for r, _ in values)
    assert gcd((hi-b)//(2*s*modulus), 65) == 1
    assert [r for r, _ in values if abs(r-b) < 2*s*modulus] == [b]
    print("switches, exponent, offset residue", bits, 2*d, intercept)
    print("b, V", b, V)
    print("quotients at 00, 01, 10, 11", *((r-b)//(2*s*modulus) for r, _ in values))
    return values, s


def threshold():
    # One left port and V, with two prime targets one normalized unit apart.
    Z = 38381833163542431939262
    steps = 'BABJJ JBAJB BAJBJ AJBBJ BJBJA JBAJB JJBBA BBAJJ'.split()
    left = 38401008467046432755390
    module = 65**8
    delta = 2*K*module
    high = C[:-1]+(42,)
    assert 65**8 > K
    boards = {}
    for lab in product(range(2), repeat=4):
        prefix = reduce(join, [word(76, Z), RAW[lab[0]]]
                        +[WRAP[x] for x in lab[1:]]+[FULL]*4+[word(1, 1)])
        assert prefix[0] == module
        for i, j in product(range(2), repeat=2):
            # E changes by 2 per neutral alternative, each with the
            # same product of ordinary factors at the other sites.
            for n in range(29):
                row = [prefix, word(76, 37863517286160830006974), RAW[i],
                       word(38, 137510028426), RAW[j]]
                bank = [C]*(28-n)+[high]*n
                boards[lab, i, j, n] = port(*row, *bank, word(42, 2199178150376))
    special = (1, 0, 1, 1)
    b, V = boards[special, 0, 1, 14]
    assert b % K == 1 and V % M == 1 and V % 27 == 2 and V % 7 == 1
    assert V % 2 == 1 and 50*V < 100*(b-delta) < 100*b < 53*V
    assert all(v == V for y, v in boards.values())
    assert gcd(V, b) == gcd(V, b-delta) == gcd(V, module) == 1
    assert len(boards) == len(set(boards.values())) == 1856
    for (lab, i, j, n), (y, v) in boards.items():
        if n:
            assert y-boards[lab, i, j, n-1][0] == -26*65**37
        if (y-b) % module == 0:
            assert lab == special
    good = [(key, val) for key, val in boards.items() if (val[0]-b) % delta == 0]
    assert len(good) == 4
    assert all(lab == special and n == 14*(2-i-j) for (lab, i, j, n), _ in good)
    points = [v for _, v in good]
    assert points[0][0] < b-delta < points[1][0] == b < points[2][0] < points[3][0]
    assert min(abs(y-b+delta) for y, _ in boards.values()) == delta
    quotients = [(y-b)//delta for y, _ in points]
    print("threshold labelled settings / distinct ports / residue hits", 2**34, len(boards), len(good))
    print("threshold quotients", quotients, [x+1 for x in quotients])
    print("threshold b, V", b, V)
    p0, x, _ = exact((points, K), steps, left)
    assert x % 3**8 == 23
    h, u = port(word(76, left))
    a = Q**8*(2*h+6*u)-(h+2*u+2*(2*h+6*u)*x)
    c = 2*(Q**8*(2*h+6*u)-a)
    p1 = p0-a*delta
    assert p1 == a*(b-delta)+2*c*V
    for y, _ in points:
        e = (y-b+delta)//(2*K)
        assert a*y+2*c*V == p1+2*a*K*e
        assert 7*a*y+14*c*V == 7*p1+14*a*K*e
    assert p1 % M == p0 % M
    print("one-step miss", p1)
    print("digits, mod 864, mod 1597^2", len(str(p1)), p1 % 864, p1 % M)
    return [p0, p1]



def primes():
    five = corners(38003784506168357267134, "10110")
    words = 'ABBJJ JBBJA ABJBJ JAJBB BJABJ JABJB BBAJJ JBABJ'.split()
    p, x, _ = exact(five, words, 38799845219111509726910)
    assert x % 3**8 == p % M == 23
    seven = corners(38254243306459624085182, "1011010")
    head = 'BAJJB BJABJ AJBBJ ABJJB ABJBJ ABBJJ JBJBA'.split()
    r, x, D = exact(seven, head+['BABJJ'], 38190418927132653588158)
    w, y, _ = exact(seven, head+['ABBJJ'], 38190418927132653588158)
    b, v = seven[0][1]
    assert x % 3**8 == y % 3**8 == 23 and y-x == 21*Q**7
    assert w-r == 42*D*Q**7*(4*v-b)
    certify([p, r, w]+threshold())


if __name__ == '__main__':
    exponent_checks()
    moving_classes()
    saturation()
    primes()
