"""First raw local binary stencils realizing the full marked fraction periods."""
from itertools import combinations
from math import prod


def rotate(a, k, n):
    k %= n
    return ((a << k) & ((1 << n)-1)) | (a >> (n-k))


def multiply(a, b, n):
    out = 0
    while b:
        low = b & -b
        out ^= rotate(a,low.bit_length()-1,n)
        b -= low
    return out


def gcd_poly(a,b):
    while b:
        while a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length()-b.bit_length())
        a,b = b,a
    return a


def exact_states(f,n,period):
    powers = [f]
    while 1 << len(powers) <= period:
        powers.append(multiply(powers[-1],powers[-1],n))
    answer = 0
    primes = tuple(q for q in (2,3,5) if period % q == 0)
    for size in range(len(primes)+1):
        for subset in combinations(primes,size):
            k = period//prod(subset)
            y = 1
            for i, power in enumerate(powers):
                if k >> i & 1:
                    y = multiply(y,power,n)
            degree = gcd_poly(y^1,(1<<n)|1).bit_length()-1
            answer += (-1)**size * (1<<degree)
    return answer


def first_stencils(n,period,mirror):
    for r in range(13):
        sites = range(0,r+1) if mirror else range(-r,r+1)
        hits = []
        for word in range(1,1<<len(sites)):
            selected = tuple(i for j,i in enumerate(sites) if word >> j & 1)
            if max(map(abs,selected)) != r:
                continue
            if mirror:
                selected = tuple(sorted(set(selected) | {-k for k in selected}))
            f = sum(1<<(k%n) for k in selected)
            states = exact_states(f,n,period)
            if states:
                hits.append((len(selected),selected,states))
        if hits:
            return r,len(hits),min(hits)
    raise RuntimeError("width bound exhausted")


def degree(u, mirror):
    z = 1
    for k in range(1,u+1):
        z = (2*z) % u
        if z == 1 or (mirror and z == u-1):
            return k
    raise ValueError("odd modulus required")


if __name__ == '__main__':
    assert next(u for u in range(3,36,2) if degree(u,False)%12 == 0) == 13
    assert next(u for u in range(3,36,2) if degree(u,True)%12 == 0) == 35
    for n,period,symmetric in [(13,45,False),(26,90,False),(52,180,False),
                                (35,45,True),(70,90,True),(140,180,True)]:
        print(n,period,symmetric,first_stencils(n,period,symmetric),flush=True)
