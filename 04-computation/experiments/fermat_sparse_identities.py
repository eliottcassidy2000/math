"""Exact controls for sparse Fermat identities. Python 3.10+, standard library."""
from functools import lru_cache
from math import isqrt
from itertools import product


def check(test):
    if not test:
        raise ArithmeticError("failed control")


@lru_cache(None)
def signed(x):
    """Minimum signed weight by examining the least digit."""
    if x < 2:
        return () if x == 0 else ((0, 1),)
    candidates = []
    for bit in ((-1, 1) if x & 1 else (0,)):
        high = tuple((e+1, s) for e, s in signed((x-bit)//2))
        candidates.append(((0, bit),) + high if bit else high)
    return min(candidates, key=len)


def bound(u, v, circle):
    r = u + v - int(not circle)
    t = (u*u + v*v if circle else u*v) + 2
    return r * (1 << (r-1)) * ((t-1).bit_length()-1)


def witness(n, a, b, circle):
    m = 1 << n
    check((a*a+b*b if circle else a*b) == (1 << m)+1)
    check(min(a,b) > 1)
    u, v = a.bit_count(), b.bit_count()
    w = u+v
    check(w*(w-1) >= m+2 if circle else u*v+w >= m+5)
    s, t = len(signed(a)), len(signed(b))
    check(m <= bound(s,t,circle))
    print(f"F_{n} {'circle' if circle else 'product'} signed={s+t} unsigned={w}")


def main():
    direct = {}
    for bits in product((-1, 0, 1), repeat=8):
        x = sum(b << i for i, b in enumerate(bits))
        direct[x] = min(direct.get(x, 9), sum(map(abs, bits)))
    for x in range(128):
        check(direct[x] == len(signed(x)))
        check(sum(b << e for e, b in signed(x)) == x)

    for n in range(2,6):
        f = (1 << (1 << n)) + 1
        pairs = []
        for a in range(isqrt(f//2)+1):
            b = isqrt(f-a*a)
            if a*a+b*b == f:
                pairs.append((a,b))
        check(pairs == [(1,isqrt(f))] + ([(20449,62264)] if n == 5 else []))
        check(len(signed(1))+len(signed(isqrt(f))) == 2)
    witness(5,20449,62264,True)
    witness(5,641,6700417,False)
    witness(6,274177,67280421310721,False)
    witness(7,59649589127497217,5704689200685129054721,False)

    # The same signed bounds fail outside the specified exponents.
    for t in (32,64,96):
        z = 1 << t
        m = 6*t
        c,d = 2*z*z-1,z**3-2*z
        a,b = z*z+1,z**4-z*z+1
        check(a*b == c*c+d*d == (1 << m)+1)
        check((len(signed(a)),len(signed(b))) == (2,3))
        check((len(signed(c)),len(signed(d))) == (2,2))
        check(m > max(bound(2,3,False),bound(2,2,True)))

    m = 1 << 33
    floors = (
        next(w for w in range(2,100) if w*(1 << (w-1))*((w*w+1).bit_length()-1) >= m),
        next(w for w in range(2,100) if bound(w//2,w-w//2,False) >= m),
        next(w for w in range(2,200000) if w*(w-1) >= m+2),
        next(w for w in range(2,200000) if (w*w)//4+w >= m+5),
    )
    check(floors == (27,28,92683,185362))
    print("n=33 bounds",floors)


if __name__ == "__main__":
    main()
