"""Exact traces on the signed cyclotomic periods as an integral group ring."""
from collections import Counter

NORMAL_ORDER = (1, 2, 4, 3, 5)


def multiply(a, b):
    out = [0] * 11
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            out[(i+j) % 11] += u*v
    return out


def trace(x):
    assert all(x[i] == x[-i] for i in range(1,6))
    return 5*x[0] - sum(x[1:6])


def summands(mask):
    bits = [(mask >> (d-1)) & 1 for d in NORMAL_ORDER]
    a = [0] * 11
    for d,c in zip(NORMAL_ORDER, bits):
        a[d] = a[-d] = c
    square = multiply(a, a)
    cube = multiply(a, square)
    numerator = trace(cube) + 3*trace(square) + 2*trace(a)
    parity = (sum(bits) + sum(c*bits[(i+1)%5] for i,c in enumerate(bits))) % 2
    assert numerator % 6 == parity * 3
    return parity


if __name__ == '__main__':
    vals = [summands(i) for i in range(32)]
    assert all(vals[i] == vals[31-i] for i in range(32))
    print('integer masks', [i for i in range(32) if not vals[i]])
    print('denominators', Counter(1 + v for v in vals))
    print('known Fermat residues', [(pow(2, 2**m, 11)+1)%11 for m in range(5)])
