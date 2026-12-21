# The fourth Farey slack band needs one bit beyond parity

Apply the [all-band cut](paley-farey-slack-third-cut-and-all-band-return.md) to h=3g+u. Write a=(u+1) mod 4 and b=(g−u−1) mod 3, and let α be the fractional inverse in that result. The return on four levels is S B~^b A^a, where S adds one mod 4, A is the order of fractional parts of 0,α,2α,3α, and B~ is the analogous order on the first three levels, fixing level 3. The order changes only at 1/3,1/2,2/3, none of which can equal α: L=s/g>6 since h≤min(b_old,d_old)−1.

Precisely, all **odd** a fail. For **even** a there is exactly **one** forbidden b in each chamber:
```
α chamber       a=0 forbidden b     a=2 forbidden b
(0,1/3)                2                  1
(1/3,1/2)              2                  0
(1/2,2/3)              1                  0
(2/3,1)                1                  2
```
All other pairs yield one cycle. A forbidden even-a pair always yields cycle lengths 2,1,1 on the compressed register (hence three full components). The odd-a cases have 2 or 4 components.

Proof: S is a 4-cycle, A a 4-cycle, B~ a 3-cycle, so a must be even by sign. For a=0 the three outcomes follow by composing S with the forward or reverse 3-cycle on {0,1,2}. For a=2 the half-turn A² is (0 2)(1 3) in the first and last chambers, and (0 1)(2 3) in the middle two. With the choice of B~ dictated by α<1/2 or α>1/2, multiplying these involutions by S B~^b gives exactly the table. For explicit replay:
```python
from fractions import Fraction
def order(f,n):
    o=sorted(range(n),key=lambda j:j*f%1)
    return {v:o[(i+1)%n] for i,v in enumerate(o)}
for f,row in zip(map(Fraction,('1/5','2/5','3/5','4/5')),
                 [(2,1),(2,0),(1,0),(1,2)]):
    A=order(f,4); B=order(f,3); B[3]=3
    for a,forbid in zip((0,2),row):
        for b in range(3):
            P=[]
            for i in range(4):
                for _ in range(a): i=A[i]
                for _ in range(b): i=B[i]
                P.append((i+1)%4)
            cycle=[]; i=0
            while i not in cycle: cycle.append(i); i=P[i]
            assert (len(cycle)==4)==(b!=forbid)
```
For a=2, a binary half-interval read α<1/2 is not enough: the extra comparison with 1/3 or 2/3 is needed to select the forbidden phase. This is the first band where the ternary inverse-half read must be refined rather than reused unchanged. It is a finite torus return theorem, not a Chan–Pak claim.
