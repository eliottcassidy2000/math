"""Exact affine checks for WIDTH.md, using only rational arithmetic."""
from fractions import Fraction as R


def margins(t):
    d = min((R(5, 2)-t)/17, (R(9, 2)-t)/62)
    z = (t-2+13*d)/4
    assert z >= d and t >= 35*d and t >= 24*d
    for x in (R(0), 2*d):
        m = 1-x
        s = d-x/2
        for u in (R(0), s):
            a = m/2-u
            w = t+d-3*m/2+8*s-u
            h = 4*s-u
            yield 'mixed', (m-w-8*s, a-w/6-8*s, 5*(w-s)/6-8*s,
                            a+h-w/3-8*s, (w-s)/2+h-8*s, m/2-4*s)
    for x in (R(0), min(2*d, 2*(z-d))):
        m = 1-x
        s = d-x/2
        for u in (s, z-x):
            a, b = m/2-u, m/2+u
            for q in (s, u/4):
                w = t+d-3*m/2+10*q-2*u
                yield 'axial', (m-w-8*q, a-8*q, b-w/6-8*q,
                                5*(w-s)/6-8*q, m/2-4*q)


for t in (R(17, 10), R(157, 90), R(43, 24), R(2)):
    for case in ('mixed', 'axial'):
        values = [v for name, v in margins(t) if name == case]
        lows = list(map(min, zip(*values)))
        assert min(lows) >= 0
        print(t, case, *lows)

# The two angular polynomials cannot vanish together on a unit direction.
# For the determinant roots write b=c/(e v). H_yy vanishes at b=9.
assert 14**2+4*35 > 0 and 9**2-14*9-35 != 0

for s in (R(201, 2000), R(297, 2945)):
    m = 2*(1-s*208/27)
    tau = 1/m-R(1, 2)
    B = (26*m+1)/62
    assert R(17, 10) < tau < R(157, 90)
    assert B > max(R(1, 5), (R(11, 2)*m+1)/17, 2*s)
    success = R(1, 2)+s/B
    print('Height, band, minimum tau', s, m, tau)
    print('Old and new width, gap, bit success', m/2, B, B-2*s, success)
assert B-2*s == R(281, 182590)
assert success == R(73937, 74218)
