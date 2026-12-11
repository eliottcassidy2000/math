"""Exact residue weights for a nonempty and an empty physical prime-debt band."""
from collections import Counter
from math import isqrt, log2


def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))


def information(z,h,p):
    words,phases,cells = Counter(),Counter(),Counter()
    for n in range(z,2*z):
        x,y = n%(1 << h), n%p
        mass = 2*n+1
        words[x] += mass
        phases[y] += mass
        cells[x,y] += mass
    total = 3*z*z
    assert sum(cells.values()) == total
    return sum((v/total)*log2(v*total/(words[x]*phases[y])) for (x,y),v in cells.items())


if __name__ == '__main__':
    assert all(map(prime,(18481,55441,46199,341879,23,1607)))
    assert 36961==23*1607
    assert [pow(n,(46199-1)//2,46199) for n in (18481,55441)]==[1,1]
    assert [pow(n,(341879-1)//2,341879) for n in (18481,55441)]==[341878,1]
    for h in (8,12,13,14,15):
        print(h, *(f'{information(1<<15,h,p):.8f}' for p in (18,19)))
