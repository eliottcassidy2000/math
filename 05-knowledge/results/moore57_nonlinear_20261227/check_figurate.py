"""Integer checks for the two shapes in FIGURATE.md. Run with Python 3.9+."""
from fractions import Fraction as F
from math import isqrt


def check_exponent():
    # Gafni–Tao, arXiv:2505.24017v1, Table 2. Use rational supersets
    # for intervals with a quadratic irrational endpoint.
    def enclose(a, sign, rad, den):
        z = isqrt(rad * 10**12)
        lo, hi = sorted(F(a, den) + sign * F(v, den * 10**6) for v in (z, z+1))
        return lo, hi

    def exact(a, b):
        return F(a, b), F(a, b)

    knots = [exact(1, 2), exact(2, 3), exact(7, 10),
             enclose(539, -1, 42121, 460), exact(165, 226),
             enclose(5831, 1, 60001, 8240), exact(42, 55), exact(97, 127),
             exact(79, 103), exact(33, 43), exact(84, 109),
             enclose(1273, -1, 128689, 1184), exact(79, 100)]
    # The upper bound on (1-x)A*(x)/2 is (a+bx)/(c+dx).
    rows = [(10,-11,4,-2), (18,-19,8,-4),
            (90,-95,12,20), (45,-44,15,2), (457,-546,244,-232),
            (90,-95,12,20), (18,-19,-132,180), (54,-57,-8,32),
            (18,-19,-108,148), (90,-95,-12,52),
            (18,-19,-36,54), (20,-18,-5,20)]
    target = F(183, 260)
    assert len(rows) == len(knots)-1
    for i, (a,b,c,d) in enumerate(rows):
        lo, hi = knots[i][0], knots[i+1][1]
        assert lo < hi and min(c+d*lo, c+d*hi) > 0
        # Minimize (target+3-4x)(c+dx)-(a+bx).
        u, v, w = -4*d, (target+3)*d-4*c-b, (target+3)*c-a
        pts = [lo, hi]
        if u > 0 and lo < -v/(2*u) < hi:
            pts.append(-v/(2*u))
        assert min(u*x*x+v*x+w for x in pts) >= 0
    print("fourth moment bound:", target, "on", len(rows), "pieces")


def tetra(t):
    return t * (t+1) * (t+2) // 6


def base(t):
    return 1 + isqrt(tetra(t)-1)


def check_graph():
    edges = 0
    for n in range(1, 41):
        for q in range(n*n+1, (n+1)**2):
            actual = {j for j in range(1, n*n)
                      if isqrt(4*q+j*j)**2 == 4*q+j*j}
            factors = {q//a-a for a in range(2, n+1) if q % a == 0}
            assert actual == factors
            edges += len(actual)
    print("graph, 1 <= n <= 40:", edges, "edges")


def sieve(top):
    prime = bytearray([1]) * (top+1)
    prime[:2] = bytes(2)
    for p in range(2, isqrt(top)+1):
        if prime[p]:
            prime[p*p::p] = bytes((top-p*p)//p + 1)
    return prime


def build_planes(top, step):
    """Each layer is the sumset of k positive tetrahedra with index starting at 1 and stride step."""
    heights = []
    t = 1
    while tetra(t) <= top:
        heights.append(tetra(t))
        t += step
    planes = [1]
    for _ in range(4):
        new = 0
        for height in heights:
            new |= planes[-1] << height
        planes.append(new & ((1 << (top+1))-1))

    def possible(x):
        assert 0 <= x <= top
        return (planes[4] >> x) & 1

    def witness(x):
        parts = []
        for k in range(3, -1, -1):
            y = next(y for y in heights if y <= x and (planes[k] >> (x-y)) & 1)
            parts.append(y)
            x -= y
        assert x == 0
        return parts
    return possible, witness


def check_cuts(step):
    # Two consecutive bases per index. Test all shifts -1, 0, 1.
    m = base(512)
    prime = sieve((m+2)**2)
    possible, witness = build_planes(6*m+5, step)
    missed = []
    for t in range(32, 513):
        for n in (base(t), base(t)+1):
            for q in range(n*n+n//4+1, n*n+(7*n+3)//4):
                if not prime[q]:
                    continue
                gaps = [q-n*n, (n+1)**2-q, q-tetra(t)]
                if all(possible(x+r) for x in gaps for r in (0, -1, 1)):
                    for x in gaps:
                        for r in (0, -1, 1):
                            assert sum(witness(x+r)) == x+r
                    if step == 1 and t == 256 and n == base(t):
                        print("t n T q gaps:", t, n, tetra(t), q, gaps)
                        print("parts:", [witness(x) for x in gaps])
                    break
            else:
                missed.append((t, n))
    assert len(missed) == {1: 9, 2: 945}[step]
    print("index stride", step)
    print("missing (t,n) pairs among", 2*(513-32), ":", len(missed))
    print("last 5:", missed[-5:])


if __name__ == "__main__":
    check_exponent()
    check_graph()
    check_cuts(1)
    check_cuts(2)
