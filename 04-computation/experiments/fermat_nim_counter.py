"""Counter invariant. Direct small residues, then all cosets modulo 2^l powers."""
from collections import Counter
from itertools import product
from math import prod
from fermat_multiplicative_degree import DIVISORS, coordinate, certify
from fermat_phase_corrections import check


def direct(n):
    k = 1 << n
    P = (1 << k)+1
    g = (3*pow(4, -1, P)) % P
    chips = [0]+[1]*(P-1)
    for level in range(4):
        if level:
            moved = [0]*P
            for z, count in enumerate(chips):
                sq = z*z % P
                moved[sq] += count
                moved[g*sq % P] += count
            chips = moved
        # Rotate a sum of 1,2,4,... consecutive shifts by its current length.
        spread = chips[:]
        for i in range(n+1):
            step = pow(2, 1 << i, P)
            spread = [v+spread[(j*step) % P] for j,v in enumerate(spread)]
        check(spread[0] == 0 and set(spread[1:]) == {2*k*(1 << level)})
    print("full counter arrays", n, P-1, "starts at levels 0-3")


def local(n):
    k = 1 << n
    P = (1 << k)+1
    J = 1+(1 << (k//2))
    ps = DIVISORS[n]+[P//prod(DIVISORS[n])]
    check(P == prod(ps) and len(ps) == len(set(ps)))
    for p in ps:
        certify(p)
    first = min(((p-1) & (1-p)).bit_length()-1 for p in ps)-n-1
    bits = []
    for level in range(4):
        t = 1 << level
        maps = [coordinate(p,t) for p in ps]

        def phase(x):
            return tuple(f(x) for f in maps)

        def add(x,y):
            return tuple((a+b)%t for a,b in zip(x,y))

        def sub(x,y):
            return tuple((a-b)%t for a,b in zip(x,y))

        def scale(x,a):
            return tuple(a*b%t for b in x)

        g = phase(3*pow(4,-1,P))
        double = phase(2)
        arrivals = Counter(add(scale(double,a),scale(g,b))
                           for a in range(2*k) for b in range(t))
        # For an eligible (a,b), exactly t^len(ps) original x's work.
        per_coset = t**len(ps)//len(arrivals)
        space = list(product(range(t),repeat=len(ps)))
        counts = {x:t**len(ps)*arrivals[x] for x in space}
        check(set(counts.values())-{0} == {2*k*t*per_coset})
        targets = [phase((1 << i)+1) for i in range(2,k-1)]
        Y = {x:sum(counts[sub(x,v)].bit_count() for v in targets)%2 for x in space}
        check(all(Y[x] == Y[add(x,g)] == Y[add(x,double)] for x in space))
        mark = sum(Y[x] ^ Y[add(x,phase(J))] for x in targets) % 2
        check(mark == int(level >= first) == int(counts[phase(J)] == 0))
        check((len(set(Y.values())) > 1) == bool(level))
        bits.append(mark)
    print("unit counter, index, first, marked bits", n, first, bits)


if __name__ == "__main__":
    direct(3)
    direct(4)
    for index in DIVISORS:
        local(index)
