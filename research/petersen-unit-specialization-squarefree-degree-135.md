# Petersen all-place unit specialization with degree at most 135

Hadamard's [monic bond specialization](https://github.com/eliottcassidy2000/math/blob/07a297dc1fe5fec3de6c974773e5695183f276cf/research/petersen-one-algebraic-integer-all-bond-sums-units.md) has degree at most 173. Two independent reductions give **135** while keeping the coordinate polynomials of degree at most four. This bound holds for one fixed number field at all finite places and one distinguished positive real embedding; it is not a minimum for number fields or an arithmetic Frobenius action.

Use outer pentagon 0,…,4, inner pentagram 5,…,9, spokes i↔i+5, and mark 9 as root. Give vertices 0,…,8 positive monomials with exponents
```
4, 1, 3, 0, 1, 1, 0, 0, 2
```
and balance the root. For each of the 191 bond shores S avoiding 9, F_S is its sum of monomials. It has a unique highest exponent. There are 65 distinct polynomials, their monic LCM L has degree 139, and its monic squarefree part R=L/gcd(L,L′) has degree 135.

**Only the radical matters.** Take the positive real root α of R−1; existence follows from R(0)=0 and R→+∞. Since R−1 is monic, α is integral. Every monic irreducible factor g of R has inverse (R/g)(α); hence every F_S(α) is a unit regardless of its factor multiplicities. Thus the component quotient for any disconnected edge support has a unit pivot as in the earlier construction. No root separate from α is chosen locally. The selected real place has positive charge on every root-free shore. The entire irreducible factor containing α need not have degree 135.

## Exact scope of the optimization

Exactly 96 assignments from {0,1,2,3,4}^9 pass the unique-highest bond test. They produce eight distinct sets of bond polynomials. The pairs (LCM degree, radical degree), counting distinct sets, are
```
(139,135), (145,141), (155,151), (155,151),
(157,153), (159,155), (164,160), (173,169).
```
Thus 135 is the sharp *radical-product degree in this positive-monomial degree-four model*, not an absolute specialization lower bound. A different polynomial congruence or a factor of R−1 can do better.

Replay (Python 3 with SymPy):
```python
from collections import defaultdict
from sympy import Symbol, Poly, ZZ
t=Symbol("t")
A=[0]*10
def e(i,j):
    A[i]|=1<<j; A[j]|=1<<i
for i in range(5):
    e(i,(i+1)%5); e(i+5,5+(i+2)%5); e(i,i+5)
def con(m):
    v=m&-m; seen=v
    while v:
        u=v&-v; v^=u
        z=A[u.bit_length()-1]&m&~seen
        seen|=z; v|=z
    return seen==m
S=[m for m in range(1,512) if con(m) and con(1023^m)]
assert len(S)==191
order=[0,2,8,5,3,1,7,4,6]
ix={a:i for i,a in enumerate(order)}
B=defaultdict(list)
for m in S:
    b=[i for i in range(9) if m>>i&1]
    B[max(ix[i] for i in b)].append(b)
w=[0]*9
sets=set()
total=0
def rec(j):
    global total
    if j==9:
        total+=1
        sets.add(tuple(sorted({sum(10**w[i] for i in b)
                  for row in B.values() for b in row})))
        return
    for a in range(5):
        w[order[j]]=a
        z=[[w[i] for i in b] for b in B[j]]
        if all(v.count(max(v))==1 for v in z): rec(j+1)
rec(0)
assert total==96 and len(sets)==8
ans=[]
for s in sets:
    L=Poly(1,t,domain=ZZ)
    for b in s:
        F=Poly(sum(int(c)*t**i for i,c in enumerate(str(b)[::-1])),t,domain=ZZ)
        L=L.lcm(F)
    ans.append((L.degree(),L.sqf_part().degree()))
assert sorted(ans)==[(139,135),(145,141),(155,151),(155,151),
                    (157,153),(159,155),(164,160),(173,169)]
```

Related checks: [outerplanar interval encoding](https://github.com/eliottcassidy2000/math/blob/5d5371c2dca006ca0f938eb07647fac4c4a6b341/research/outerplanar-bond-unit-frobenius-and-interval-criterion.md) explains why one marked cut order can make norms easy; [K5 versus K6](https://github.com/eliottcassidy2000/math/blob/682098d1421195bb6dc184045bb5e2b7512840e6/research/complete-graph-cyclotomic-mononomial-k5-k6.md) warns that a single failing factor suffices, irrespective of its multiplicity; the [finite-horizon Petersen Frobenius test](https://github.com/eliottcassidy2000/math/blob/321b27ae01db8546b70d2511d4cc1dd5b6352612/research/petersen-truncated-frobenius-orbit-exact-dyadic-degree.md) is a different degree budget, since the current specialization does not impose the orbit.
