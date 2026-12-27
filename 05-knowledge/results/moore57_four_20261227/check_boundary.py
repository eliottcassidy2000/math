"""Labelled five-vertex tournaments and two primitive representatives."""
from itertools import permutations, combinations
from collections import Counter
from math import gcd, isqrt


def paths_at_five():
    pairs = list(combinations(range(5),2))
    paths = [list(zip(p,p[1:])) for p in permutations(range(5))]
    totals = Counter()
    for mask in range(1 << len(pairs)):
        arcs = {e if mask>>i & 1 else e[::-1] for i,e in enumerate(pairs)}
        totals[sum(all(e in arcs for e in p) for p in paths)] += 1
    assert totals[5] == 240 and totals[7] == 0 and sum(totals.values())==1024
    print('Hamiltonian paths and multiplicities',sorted(totals.items()))


if __name__=='__main__':
    paths_at_five()
    primitive = [(s,d) for s in range(1,33) for d in range(1,s)
                 if s*s+d*d==1025 and gcd(s,d)==1]
    assert primitive==[(31,8),(32,1)]
    print('norm 1025',primitive)
    for k in range(3,24,2):
        r=2**k
        s,d=r-1,isqrt(2*r)
        assert s*s+d*d==r*r+1 and s>d and gcd(s,d)==1
        inside=(d+2*s)**2<5*s*s
        assert inside==(k>=7)
        if k<=7:
            print('r, second point, reciprocal triangle',r,(s,d),inside)
