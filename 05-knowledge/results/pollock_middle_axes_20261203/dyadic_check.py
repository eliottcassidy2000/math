"""Finite congruence certificate for all exponents 3*l in the octahedral lane."""
from collections import defaultdict

CHARTS = (
    (6, 21, (1, 1, 1), 66),
    (3, 5, (1, 1, 1), 2),
    (7, 21, (1, 1, 4), 124),
    (6, 39, (1, 1, 1), 14),
    (6, 39, (1, 1, 1), 30),
    (5, 13, (1, 1, 2), 12),
    (7, 63, (1, 1, 1), 94),
    (7, 73, (1, 1, 1), 86),
    (5, 9, (1, 1, 2), 32),
)


def three_square_certificate(value):
    modulus = 4096
    value %= modulus
    while modulus >= 8 and value % 4 == 0:
        modulus //= 4
        value //= 4
    return modulus >= 8 and value % 8 != 7


def octahedron(x):
    return (2*x**3 + x) // 3


def main():
    coverage = defaultdict(list)
    for chart, (j, t, form, s) in enumerate(CHARTS, 1):
        b = 3 * 2**(3*j) - 4*t**3*sum(a**3 for a in form) - 2*s**3
        den = 12*t
        assert 0 < b <= 12*t**3
        small = 2**(35-j)
        assert b*small**2 > 6*s*s*small + 2*t*sum(form) + 7*s
        assert 2*b*small > 6*s*s
        assert small * (2**36-1) % (4096*den) == 0
        for ell in range(35, 71):
            m = 2**(ell-j)
            n = 2**(3*ell) + 1
            num = b*m*m - 6*s*s*m - (2*t*sum(form)+7*s)
            assert 3*(n - octahedron(1+s*m) - 2*sum(octahedron(a*t*m) for a in form)) == num*m
            residual, remainder = divmod(num, den)
            if remainder:
                continue
            test = 2*residual if form == (1, 1, 2) else residual
            if three_square_certificate(test) and (form != (1, 1, 4) or residual % 8 != 3):
                coverage[ell % 36].append(chart)
    assert set(coverage) == set(range(36))
    print('First admissible chart for each residue from 0 through 35:')
    print(' '.join(str(coverage[i][0]) for i in range(36)))


if __name__ == '__main__':
    main()
