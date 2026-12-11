"""Aligned global sibling collisions over prime-power CRT factors."""
from functools import reduce
from itertools import product
from math import gcd
from operator import xor


def normalize(m, n, modulus):
    if gcd(n, modulus) == 1:
        return (m*pow(n,-1,modulus) % modulus, 1)
    return (1, n*pow(m,-1,modulus) % modulus)


def local_children(point, modulus):
    m,n = point
    return tuple(normalize(u,v,modulus) for u,v in ((2*m-n,m),(2*m+n,m),(m+2*n,n)))


def value(address, moduli, depth):
    if depth == 0:
        return 0
    children = set(zip(*(local_children(pt,m) for pt,m in zip(address,moduli))))
    return reduce(xor, (1+value(child,moduli,depth-1) for child in children), 0)


def local_options(p,e):
    m = p**e
    witness = next(a for a in range(2,p) if pow(a,(p-1)//2,p) == p-1)
    root = pow(witness,(m-m//p)//4,m)
    assert (root*root+1)%m==0
    return (((0,1),(1,0)), ((1,1),(m-1,1)), ((root,1),(m-root,1)))


if __name__ == "__main__":
    for factors in [((17,1),), ((17,2),), ((17,1),(41,1)),
                    ((17,1),(41,1),(73,1)), ((641,1),(6700417,1))]:
        moduli = [p**e for p,e in factors]
        options = [local_options(p,e) for p,e in factors]
        rows = [list(product(*row)) for row in zip(*options)]
        assert all(value(pt,moduli,1) == 0 for row in rows for pt in row)
        losses = [sum(value(pt,moduli,2) == 0 for pt in row) for row in rows]
        count = 2**len(factors)
        assert losses == [count-2, count-2, count]
        print(moduli, losses, "joint losses", sum(losses))
