"""Exact margins for the long-axis Poisson split."""
from fractions import Fraction as R

theta = R(27, 208)
m0 = (theta-R(1, 33))/(R(1, 4)+theta/2-R(3, 33))
alpha = theta*(1-m0/2)
d0 = m0/4-alpha
edge = (R(1, 5)+4*d0-m0/2)/d0
assert (m0, alpha, d0, edge) == (R(1366, 3075), R(207, 2050), R(31, 3075), R(56, 31))
assert alpha < R(1188, 11765) and 3*m0-1 == 33*d0
print('Band exponent, maximum, saving, endpoint', m0, alpha, d0, edge)
print('Original sign, tenth excess', alpha/(1-d0), alpha*(10-R(262, 27)))
print('Bit success and overlap gap at endpoint', R(1, 2)+2*alpha/m0, m0/2-2*alpha)

eps = R(1, 800)
cut = R(11, 25)
middle = R(7, 4)
data = {}
def record(name, *bounds):
    data.setdefault(name, []).append(bounds)

for m in (4*alpha, cut, m0):
    d = m/4-alpha
    b0 = m/2+edge*d
    record('outer', 5*b0-1-20*d, b0-20*d, R(1, 50)-d)
    for mixed in (True, False):
        for l in ((0, R(1, 2)) if mixed else (R(1, 2), middle, edge)):
            u = l*d
            a, b, h = m/2-u, m/2+u, 8*d-u
            w = 1-2*m+18*d-(d+u if mixed else 2*u)
            assert 4*d-u >= 0 and m/2 > 8*d and w > 0
            if mixed:
                wb = 1-m-u+3*d
                record('mixed second shift', 4*a-wb-28*d, 2*wb-b-56*d)
            row = (m-w-16*d, a-w/6-16*d, 5*w/6-16*d,
                   a+h-w/3-16*d, w/2+h-16*d)
            assert w+16*d-m == -row[0]
            if l <= middle or m <= cut:
                record('old estimate', *row)
            if not mixed and m >= cut and l >= middle:
                first, second, third, fourth, last = row
                assert h > eps/2
                record('long axis', first-8*eps, a-16*d-8*eps,
                       second+2*u-8*eps, third-8*eps, fourth+2*u-8*eps, last-8*eps)
                record('rare directions', first, second+eps/4, third-eps/8,
                       fourth-eps/8, last-eps/8)
                if m == m0 and l == edge:
                    print('Old uncovered margin',second)
                    assert second == -R(1, 6150)
for name, rows in data.items():
    margins = list(map(min, zip(*rows)))
    print(name, *margins)
    assert min(margins) >= 0
    if name in ('long axis', 'rare directions'):
        assert min(margins) > 0
