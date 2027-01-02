"""Exact algebra and boundary probes. Run with python3 -B and SymPy at repo root."""
from fractions import Fraction as Q
from itertools import product
import sympy as s


def margins():
    alpha, theta = Q(162, 1603), Q(27, 208)
    m0 = (theta-Q(1, 34))/(Q(1, 4)+theta/2-Q(3, 34))
    assert m0 == Q(710, 1603) and theta*(1-m0/2) == alpha
    assert alpha < Q(189, 1861) < Q(27, 262)
    d0 = m0/4-alpha
    assert d0 == Q(31, 3206)
    assert alpha*(10-Q(262, 27)) == Q(48, 1603)
    scale, cutoff = m0/(1-d0), d0/(1-d0)
    assert scale/4-cutoff == alpha*(1+cutoff) == theta*(1+cutoff-scale/2) == Q(324, 3175)
    assert Q(1, 4)-Q(3, 8) < 0 and theta*(Q(3, 8)-Q(1, 2)) < 0
    print("width, radius, exponent, saving:", m0, 1-m0/2, alpha, d0)
    print("10th excess, sharp sign exponent:", alpha*(10-Q(262, 27)), alpha/(1-d0))

    def hb(k):
        a = Q(2, (k-1)**2*(k+2))
        return a, a+Q(3*k-2, k*(k-1)*(k+2))

    assert hb(6) == (Q(1, 100), Q(23, 300))
    assert hb(5) == (Q(1, 56), Q(31, 280))
    left = Q(43, 100)
    v1 = min(hb(6)[1]*m/2-hb(6)[0]-(m/4-alpha) for m in (4*alpha, left))
    v2 = min(hb(5)[1]*(m/2+Q(57, 20)*(m/4-alpha))-hb(5)[0]-(m/4-alpha)
             for m in (left, m0))
    assert min(v1, v2) > 0
    print("outer margins HB6 and HB5:", v1, v2)
    table = []
    for m in (left, m0):
        d = m/4-alpha
        for u in (0, Q(57, 20)*d):
            a, b = m/2-u, m/2+u
            boxes = [(2*d,), (4*d,), (4*d-u, 4*d+u), (8*d-u, 8*d+u)]
            assert all(min(box) > 0 and sum(box) == d*2**j
                       for j, box in enumerate(boxes, 1))
            offsets = [boxes[0][0]-b, boxes[1][0]-b, boxes[2][0]-a, boxes[3][0]-a]
            assert offsets[2] == boxes[2][1]-b and offsets[3] == boxes[3][1]-b
            assert max(offsets) == 8*d-m/2 < 0
            w = 1+sum(offsets)
            assert w == 1-2*m-2*u+18*d > 0
            h = boxes[-1][0]
            row = (m-w-16*d, a-w/6-16*d, 5*w/6-16*d,
                   a+h-w/3-16*d, w/2+h-16*d)
            assert min(row) >= 0 and w+2*max(offsets) == -row[0]
            if m == m0 and not u:
                assert row[0] == 0 and w+max(offsets) > 0
                assert a-w/4-16*d < 0 and w/2-16*d < 0
            table.append(row)
    print("four vertices, minimum of each terminal margin:", *map(min, zip(*table)))
    print("balanced hostile controls: first-order Taylor, W^1/4/A, W^(-1/2) all fail")


def angular():
    x, y, v, a, b, c, d, z = s.symbols('x y v a b c d z', positive=True)

    def direction(g, j, k):
        return j*g.diff(x)+k*g.diff(y)

    P = a*c + 3*(a*d+b*c)*v - 15*b*d*v**2
    H = 16*direction(direction(s.sqrt(x*y).diff(y, 2), a, b), c, d)
    f = v**(-s.Rational(3, 2))*P
    assert s.simplify(H-y**(-3)*f.subs(v, x/y)) == 0
    poly = s.cancel(v**5*(12*f*f.diff(v, 2)-16*f.diff(v)**2))
    assert s.simplify(s.hessian(H, (x, y)).det().subs(x, v*y)*y**10*v**5-poly) == 0
    expected = 6480*v**2*(a+b*v)*(a**3-25*a**2*b*v+175*a*b**2*v**2+105*b**3*v**3)
    assert s.expand(s.discriminant(poly.subs(d, 1), c)-expected) == 0
    disc = s.Poly(expected.subs({b: 1, v: 1})/6480, a)
    assert disc.degree() == 4 and disc.gcd(disc.diff()).degree() == 0
    assert s.expand(s.discriminant(P, v) - (9*(a*d+b*c)**2+60*a*b*c*d)) == 0
    series = s.series((1+v)**s.Rational(3, 2)*(1+z*v)**(-3), v, 0, 5).removeO()
    third, fourth = [s.Poly(s.expand(series).coeff(v, j)*n, z)
                     for j, n in [(3, 16), (4, 128)]]
    assert third.all_coeffs() == [-160, 144, -18, -1]
    assert fourth.all_coeffs() == [1920, -1920, 288, 24, 3]
    assert third.gcd(fourth).degree() == 0
    # Unnormalized directions with h+k=10 and hk=-15. Rescaling preserves zeros.
    hostile = {a: 5+2*s.sqrt(10), c: 5-2*s.sqrt(10), b: 1, d: 1}
    assert s.simplify(P.subs(hostile)+15*(v-1)**2) == 0
    assert s.simplify(poly.subs(hostile).subs(v, 1)) == 0
    assert s.simplify(poly.diff(v).subs(hostile).subs(v, 1)) == 0
    assert s.simplify(poly.diff(v, 2).subs(hostile).subs(v, 1)) != 0
    print("mixed derivative, Hessian, angular discriminants, Taylor gcd: passed")
    print("hostile angular zero: multiplicity exactly 2")


def toy():
    # Finite model of normalized spectator weights, with opposite signs.
    weights = [Q(2, 5), Q(3, 5)]
    f = [Q(3), Q(-2)]
    u = 5
    fields = [[v*(1+Q(sign, u*u)) for v, sign in zip(f, signs)]
              for signs in product((-1, 1), repeat=2)]
    def moment(p):
        return sum(w*v**p for w, v in zip(weights, f))
    target = moment(2*u)/moment(2*u-2)
    ratios = []
    for choices in product(range(len(fields)), repeat=u-1):
        masses = weights[:]
        for i in choices:
            masses = [t*v*v for t, v in zip(masses, fields[i])]
        ratios.append(sum(w*v*v for w, v in zip(masses, f))/sum(masses)/target)
    lo = ((1-Q(1, u*u))/(1+Q(1, u*u)))**(2*u-2)
    assert lo <= min(ratios) < 1 < max(ratios) <= 1/lo
    print("toy spectator tests:", len(ratios), "relative ratios straddle one")
    x, y = Q(1, 26), Q(1, 290)
    assert 26**4 < 80**3 and 290**4 < 2000**3
    cost = 1/((1-x)**2*(1-y)) + 3*y/((1-x)*(1-y)**2) - 1
    assert cost == Q(1004087, 10440125) < Q(97, 1000)
    lifts = {(4*(a+b), a+3*b) for a,b in product(range(21), repeat=2)}
    assert len(lifts) == 21**2 and 80*2000 == 20**4
    assert all((8*j, 4*j) in lifts for j in range(21))
    print("dilation cost below", cost, "valuation pairs", len(lifts))
    # A constant Gram kernel and a flat vector N^(-3/4).
    for t in range(2, 10):
        n = t**4
        assert n*n*Q(1, t**3)**2 == t*t  # coherent quadratic form
        assert n*Q(1, t**3)**2 == Q(1, t*t)  # diagonal only
    print("rank-one coherent controls: N=2^4,...,9^4")


if __name__ == "__main__":
    margins()
    angular()
    toy()
