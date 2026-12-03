"""Run with Python 3. Verifies the finite marked calibration and actual arc edit."""
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"prime_transport_fifth_repair_20261203"))
from repair_family import prefixes, rooted_profile, delta_edges, dual

def board(word):
    n=(1+isqrt(1+8*len(word)))//2
    out=[0]*n
    for (u,v),bit in zip(combinations(range(n),2),word):
        a,b=(u,v) if bit=="1" else (v,u)
        out[a]|=1<<b
    return out
L,U,V=map(board,["110111110111101111110","111011111110011111111111111011111010","110111111110001111111110111111111110"])
p=[0,1,2,4,3,5,6,7,8]
V=[sum(((V[p[i]]>>p[j])&1)<<j for j in range(9)) for i in range(9)]
assert [rooted_profile(T,r) for T,r in [(L,5),(U,7),(V,7)]]==[(49,49,13),(343,343,103),(343,343,91)]
assert [prefixes(U,7),prefixes(V,7)]==[(1,1,3,7),(1,1,4,12)]
assert delta_edges(dual(U),dual(V))==[(7,1),(4,3),(6,7)]
F=lambda j:(j**3-j)//6
height=lambda v:2*sum(map(F,v))+1
for k,q,low,up in [(5,3221,[2,3,4,14,19],[3,11,13,21,38]),
                   (9,50261,[2,3,6,12,53],[3,2,17,37,100]),
                   (11,200789,[2,5,7,37,82],[3,6,7,35,161])]:
    assert q==98*2**k+85 and all(q%d for d in range(2,isqrt(q)+1))
    assert len(set(up))==len(set(low))==5 and min(up+low)>=2
    assert max(up[:-1]+[4])<=up[-1]-k-10 and 4 not in up[:-1]
    assert (height(low),height(up),height([4]+up[1:]))==(q,7*q-12,7*q)
assert not any(height([3,*rows,J])==7*281-12 for J in range(11,19)
    for rows in combinations([i for i in range(2,J-10) if i not in (3,4)],3))
print("Three four-flip calibrations and the 281 obstruction verified.")
