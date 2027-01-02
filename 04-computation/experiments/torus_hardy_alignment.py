"""Finite algebra and adversarial tests for the Hardy angular/entropy notes."""
from fractions import Fraction as Q

import sympy as s


def angular():
    v, a, b, c, d, h = s.symbols("v a b c d h")
    f = v**(-s.Rational(3, 2))*(a*c+3*(a*d+b*c)*v-15*b*d*v**2)
    g = -3*f-v*f.diff(v)
    det = s.expand(v**5*(12*f*f.diff(v, 2)-16*f.diff(v)**2))
    assert s.simplify(det-4*v**5*(f.diff(v)*g.diff(v)-g*f.diff(v, 2))) == 0
    delta = s.discriminant(det.subs(d, 1), c)
    delta0 = (h+1)*(h**3-25*h**2+175*h+105)
    assert s.expand(delta.subs(a, b*v*h)-6480*v**6*b**4*delta0) == 0
    for fn, factor, poly in [(f, 3, h**2-10*h-15),
                             (g, s.Rational(45, 4), h**2-14*h-35)]:
        wr = s.Matrix([fn, fn.diff(v)]).jacobian([c, d]).det()
        assert s.simplify(wr.subs(a, b*v*h)-factor*b**2*poly/v) == 0
        assert s.discriminant(poly, h) != 0
        res = s.resultant(delta0, poly, h)
        assert res != 0
        print("Wronskian polynomial, remainder, resultant:",
              poly, s.rem(delta0, poly, h), res)


ALPHA, END = Q(297, 2945), Q(1314, 2945)
d0 = END/4-ALPHA
assert ALPHA == Q(27, 208)*(1-END/2) < Q(1188, 11765)
assert d0 == Q(63, 5890) and (3*END-1)/d0 == Q(1994, 63)
split = Q(11, 25)
p0 = Q(262, 27)


def minimum(name, rows):
    result = list(map(min, zip(*rows)))
    print(name, *result)
    assert min(result) >= 0


def schedules(conditional=False):
    if conditional:
        alpha, end = Q(3569, 36588), Q(3889, 9147)
        start = Q(41, 100)
        lo, mid, hi = Q(3, 4), Q(5, 4), Q(3)
        assert 1-alpha*Q(836, 83) == Q(160, 9147)
        assert alpha == Q(83, 670)*(1-end/2) < Q(1909, 19548)
        assert 3*end-1 == Q(63, 2)*(end/4-alpha)
        checks = []
        for m in (4*alpha, start):
            d = m/4-alpha
            checks.append((3*m-1-30*d, m/2-30*d, Q(1, 90)-d))
        minimum("Conditional HB6", checks)
    else:
        alpha, end = ALPHA, END
        start = 4*alpha
        lo, mid, hi = Q(3, 5), Q(6, 5), Q(116, 63)
    d0 = end/4-alpha
    print("m*, alpha, d*, sharp sign:", end, alpha, d0, alpha/(1-d0))
    outer = []
    for m in (start, end):
        d = m/4-alpha
        b = m/2+hi*d
        outer.append((5*b-1-20*d, b-20*d, Q(1, 50)-d))
    minimum("HB5", outer)
    # Each entry is an actual box. L = long only, V = equal scaled
    # lengths, +/- = mixed with near-axis / exceptional directions.
    # For '-' we count just the enclosing square in scaled coordinates.
    for pattern, slopes, saving, refine in [
            ("-LLV", (0, lo), Q(4, 5), False),
            ("+-LV", (0, lo), Q(7, 8), False),
            ("L-LV", (lo, mid), Q(7, 8), False),
            ("++VV", (0, lo), 1, False),
            ("L+VV", (lo, mid), 1, True),
            ("LLVV", (mid, hi), 1, True)]:
        for left, right, refined in (
                [(start, split, False), (split, end, True)] if refine and not conditional
                else [(start, end, False)]):
            rows = []
            for m in (left, right):
                d = m/4-alpha
                for slope in slopes:
                    u = slope*d
                    a, b, g = m/2-u, m/2+u, saving*d
                    offsets = []
                    for i, kind in enumerate(pattern, 1):
                        rate = g if '-' in pattern[:i-1] else d
                        vol = (2**i)*rate
                        if kind == 'L':
                            assert vol >= 0
                            offsets.append(vol-b)
                        else:
                            skew = d/(5 if i == 1 else 4) if kind in '+-' else 0
                            short = vol/2-skew-u
                            long = vol/2+skew+u
                            assert short >= 0 and short+long == vol
                            if kind == '-':
                                long -= 2*skew
                                assert short+long == vol-2*skew
                                assert 2**i*g+2*skew == vol
                            assert long-b >= short-a
                            offsets.append(long-b)
                    assert max(offsets) == 8*g-m/2 < 0
                    w = 1+sum(offsets)
                    table = {"-LLV": (Q(84, 5), 2), "+-LV": (Q(339, 20), 1),
                             "++VV": (Q(309, 20), 0), "L-LV": (Q(71, 4), 2),
                             "L+VV": (Q(65, 4), 1), "LLVV": (18, 2)}
                    coeff, tilt = table[pattern]
                    assert w == 1-2*m+coeff*d-tilt*u
                    h = 8*g-u
                    margins = [m-w-16*g, a-w/6-16*g, 5*w/6-16*g,
                               a+h-w/3-16*g, w/2+h-16*g]
                    assert 2*max(offsets)+w == -margins[0]
                    if refined:
                        e = 99*u/58
                        assert g == d and e <= 2*u
                        margins[1] += e/3
                        margins[3] -= e/3
                        if pattern == 'LLVV' and m == end and slope == hi:
                            assert margins[1] == margins[3] == 5*b-1-20*d == 0
                        margins += [b-w/6-16*d, a-b/6-16*d+w-b, w-b,
                                    b-w/2-3*e, m-w/2-2*e-16*d, b-5*e]
                    rows.append(margins)
            minimum(pattern+(" refined" if refined else " ordinary"), rows)
    if conditional:
        return
    for slope in (0, hi):
        u = slope*d0
        w = 1-2*end+18*d0-2*u
        old = end-w-16*d0 if slope == 0 else end/2-u-w/6-16*d0
        assert old < 0
        print("Uncorrected LLVV failure at slope", slope, old)


def projection():
    # Orthogonal positive inputs. The two sampled functions nearly agree,
    # but the Gram matrix has an unrelated large eigenvalue as well.
    z = s.Matrix([1, 0, 0])
    spectator = s.Matrix([0, 1, 0])
    assert z.dot(spectator) == 0
    for u in (2, 8, 32):
        scale = u**3
        eps = s.Rational(1, u**2)
        V = scale*s.Matrix([[1, 1, 0], [s.I*eps, 0, 0], [0, 0, 12]])
        K = V.H*V
        captured = K*spectator*spectator.H*K/(spectator.H*K*spectator)[0]
        residual = K-captured
        assert captured.rank() == 1 and residual.is_positive_semidefinite
        assert (z.H*residual*z)[0] == scale**2*eps**2
        assert (z.H*captured*z)[0] == scale**2
        assert residual[2, 2] == 144*scale**2 and residual.rank() == 2
    print("Disjoint inputs: missed energy / captured energy = u^-4.")
    print("Hostile control: captured energy grows as u^6, residual rank 2.")


def entropy():
    alpha = ALPHA
    print("Tenth excess, moving and k=5 entropy ceilings at saturation:",
          alpha*(10-p0), 1-p0*alpha, (1-p0*alpha)/(1-p0/10))
    assert alpha*(10-p0) == Q(88, 2945)
    assert 1-p0*alpha == Q(63, 2945)
    assert (1-p0*alpha)/(1-p0/10) == Q(1701, 2356)
    assert p0/(p0-2) == Q(131, 104)
    # X=L^10 cells, one L-high value and the other cells of height one.
    # Fixed orders 8 and 10 miss the higher-order concentration.
    for L in (2, 5, 20, 200):
        X = L**10
        A = lambda p: X-1+L**p
        assert A(8) < 2*X and A(10) < 2*X and A(12) > X*L**2
        assert Q(A(10), A(8)) < 2 and Q(A(12), A(10)) > Q(L**2, 2)
    print("One-cell control: k=4 quotient < 2, k=5 quotient > L^2/2.")


if __name__ == "__main__":
    angular()
    schedules()
    schedules(True)
    projection()
    entropy()
