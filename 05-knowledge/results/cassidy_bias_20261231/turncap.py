"""Rational checks for the anisotropic second shift. Standard Python 3."""
from fractions import Fraction as Q


theta = Q(27, 208)
m0 = (130*theta-Q(9, 5))/(130*(Q(1, 4)+theta/2)-7)
alpha = theta*(1-m0/2)
d0 = m0/4-alpha
slope = (Q(1, 5)+4*d0-m0/2)/d0
assert (m0, alpha, d0, slope) == (Q(402, 905), Q(1188, 11765), Q(237, 23530), Q(428, 237))
assert alpha < Q(162, 1603)
assert alpha/(1-d0) == Q(2376, 23293)
assert alpha*(10-Q(262, 27)) == Q(352, 11765)
print("Width, cap, saving, slope", m0, alpha, d0, slope)
print("Tenth excess and sharp sign", alpha*(10-Q(262, 27)), alpha/(1-d0))

# Scaled model x^(-1/2)y^(-1/2) and x^(1/2)y^(-3/2).
def ff4(x):
    return x*(x-1)*(x-2)*(x-3)


P = ff4(Q(-1, 2))
R = ff4(Q(1, 2))
S = ff4(Q(-3, 2))
assert P*S-P*R != 0
print("Fourth derivative determinant after row and column scaling", P*S-P*R)
hb, bad, terminal = [], [], []
for m in (4*alpha, m0):
    d = m/4-alpha
    b = m/2+slope*d
    hb.append((5*b-1-20*d, b-20*d, Q(1, 50)-d))
    for mixed in (True, False):
        for u in ((0, d/2) if mixed else (d/2, slope*d)):
            a, b = m/2-u, m/2+u
            boxes = [(2*d,), (d-u, 3*d+u) if mixed else (4*d,),
                     (4*d-u, 4*d+u), (8*d-u, 8*d+u)]
            assert all(min(box) >= 0 and sum(box) == 2**i*d
                       for i, box in enumerate(boxes, 1))
            offsets = [box[-1]-b for box in boxes]
            assert all(box[0]-a <= box[-1]-b for box in boxes if len(box) == 2)
            assert max(offsets) == 8*d-m/2 < 0
            w = 1+sum(offsets)
            assert w == 1-2*m+18*d-(d+u if mixed else 2*u)
            h = 8*d-u
            terminal.append((m-w-16*d, a-w/6-16*d, 5*w/6-16*d,
                             a+h-w/3-16*d, w/2+h-16*d))
            assert w+2*max(offsets) == -terminal[-1][0]
            if mixed:
                wb = 1+offsets[0]+d-m/2
                assert wb == 1-m-u+3*d
                bad.append((4*a-wb-28*d, 2*wb-b-56*d))
            if m == m0 and u == 0:
                assert m-(1-2*m+18*d)-16*d < 0
                assert terminal[-1][0] == Q(1, 4706)
            if m == m0 and u == slope*d:
                assert terminal[-1][1] == 0 and hb[-1][0] == 0
for name, rows in (("HB5", hb), ("bad directions", bad), ("terminal", terminal)):
    checks = list(map(min, zip(*rows)))
    print("Minimum margins", name, *checks)
    assert min(checks) >= 0
print("Pure second shift fails at balance. The new tight vertex is off balance.")
