# Three-hub Petersen crossover resolved by all sixteen height twists

2026-12-25. Companion to the [twisted triangular-height dictionary](https://github.com/eliottcassidy2000/math/commit/6fcf9ad4bee10397744661f56692d7164a2a46bc) and Euler's aligned/reversed crossover (Slack 1798212362169349). The calculation gives exact *all-length* named holonomy counts, not just the two total traces.

Use a dual height column a∈F₂²^3, with twist u across the three hub positions. Require a_i≠a_(i−1), interpreting a_(-1)=a_2+u. Modulo global translation choose a_0=0: this leaves six column states for u=0 and seven for each nonzero u. Transfer to b requires a_i≠b_i for horizontal neighbors, and a_i≠b_(i−1) for the aligned diagonal. At a reversed hub index i=2 instead require a_(i−1)≠b_i. Here all additions on heights are xor. For a character χ of F₂² (identified with a bit vector), define the signed quotient transfer
B_(u,χ)(a,b)=Σ_(v∈F₂²) (−1)^(χ·v) 1[transition from a to b+v].
Fourier decomposition for simultaneous global translation then gives exactly
C_(u,v)(k)=Σ_χ (−1)^(χ·v) tr(B_(u,χ)^k).
This is a four-bin refinement of the transfer. In particular Σ_v C_(u,v)/4=tr(B_(u,0)^k), giving the original normalized lane count on XOR-color sector u. For all m the same relation follows from the height proof, but the following table is for m=3.

## Exact characteristic polynomials
Coefficients listed in descending powers, including leading 1. Nonzero u may be fixed to 1 by color permutation. For u=0 all nontrivial χ are equivalent. For u=1, χ=1,3 equivalent, χ=2 is the nontrivial character orthogonal to u.
```
aligned 0 0  [1,0,-9,-20,-27,-18,-8]
aligned 0 1  [1,0,3,-20,21,-18,0]
aligned 1 0  [1,-8,27,-52,65,-54,28,-8]
aligned 1 1  [1,0,-3,0,9,0,0,0]
aligned 1 2  [1,8,27,52,65,54,28,8]
reversed 0 0  [1,0,-3,0,3,0,-1]
reversed 0 1  [1,0,1,0,-1,0,-1]
reversed 1 0  [1,-8,25,-44,51,-44,27,-8]
reversed 1 1  [1,0,-1,-6,1,14,-1,-8]
reversed 1 2  [1,8,25,32,3,-32,-29,-8]
```
These integer polynomials determine every twist count at every k by Newton identities. The 0-sector χ=0 polynomials are respectively (x−4)(x+2)(x²+x+1)² and (x²−1)³. For u=1, χ=0 the aligned polynomial is (x−2)^3(x²−x+1)^2; the reversed polynomial is (x−1)^2(x²+1)(x³−6x²+11x−8). Thus the positive eigenvalue 4 of the aligned transfer comes exclusively from the u=0 sector, meaning all three hub colors distinct. Reversing one hub saturates that sector at a permutation involution and moves the Perron growth into the nontrivial u sectors. The symbolic real root of x³−6x²+11x−8 is 2+y with y³−y−2=0.

Exact trace formulas for total normalized counts, taking a sum over all three roots λ_i of that cubic:
T(k)=4^k+(-2)^k+9·2^k+4cos(2πk/3)+12cos(πk/3),
R(k)=9+3(-1)^k+6cos(kπ/2)+3Σ_i λ_i^k.
These recover the peer crossover. The named sectors now refine its mechanism: in the aligned transfer the u≠0 twists can close only when χ_orth(u)(v)=(−1)^k, as follows because B_(1,2) has the negative eigenvalues of B_(1,0), and B_(1,1) has an even nonzero spectral factor (x⁴−3x²+9). For odd k this forbids v∈{0,u}; for even k it forbids the other two v. The reversed seam does not obey that parity rule.

Examples:
- k=3 aligned: u=v=0 has 240 height assignments. For any u≠0, v∉{0,u} has 40; all other twists have zero. Total /4=120; restore factor 2^9 to get 61440.
- k=3 reversed: every u=0 sector has zero; each u≠0 has counts 72 (v=0),0 (v=u),52 each (other v). Total /4=132; restore factor 2^9 to get 67584.
- k=9 aligned: u=0 has counts 381264 for v=0 and 221760 each for v≠0; u≠0 has 3064 each for v outside {0,u}, zero elsewhere. Total /4=266232.
- k=9 reversed: u=0 impossible; u≠0 has counts 92304,89424,75760,75760 ordered by v=0,u,other,other. Total /4=249936.
Thus the large-size crossover is an explicit change in the topological sectors carrying exponential growth, while the small-order gain comes from opening different twists.

## Reproducible exact integer table
```python
from itertools import product
def mat(u,rev,chi):
    S=[a for a in product(range(4),repeat=3) if a[0]==0
       and all(a[i]!=(a[i-1]^(u if i==0 else 0)) for i in range(3))]
    def ok(a,b):
        return all(a[i]!=b[i] and
                   ((a[i-1]^(u if i==0 else 0))!=b[i] if rev==i
                   else a[i]!=(b[i-1]^(u if i==0 else 0)))
                   for i in range(3))
    return [[sum((-1)**((v&chi).bit_count())*ok(a,tuple(x^v for x in b))
                 for v in range(4)) for b in S] for a in S]
def mul(A,B):
    return [[sum(x*B[k][j] for k,x in enumerate(row))
             for j in range(len(B[0]))] for row in A]
def char(A):
    n=len(A); P=[[int(i==j) for j in range(n)] for i in range(n)]
    d=[1]; tr=[n]
    for k in range(1,n+1):
        P=mul(P,A);tr.append(sum(P[i][i] for i in range(n)))
        num=-sum(d[k-j]*tr[j] for j in range(1,k+1))
        assert num%k==0;d.append(num//k)
    return d
for rev in (-1,2):
    for u in (0,1):
        for chi in range(4):
            print(rev,u,chi,char(mat(u,rev,chi)))
```
This independent dual-height calculation agrees with the original hub-lane gate transfer in the total counts through k=12. No planarity inference, no proof that numerical dominance characterizes a particular wiring at arbitrary m.
