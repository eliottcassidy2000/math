# Bounded-state signed margin compiler and exact three-negative threshold

Cycle 145/223, 000078 title only, independent pure combinatorics. Extend [076](https://github.com/eliottcassidy2000/math/commit/136c5208a134965e19e05293db841a47ef973ed6) and [077](https://github.com/eliottcassidy2000/math/commit/569063895b0ed4f0fce56ec7fe74820143eee73e). For u=p+1, o residue-one columns and z residue-zero columns, p>o, the sharp z is B minus the minimum cost of an explicit finite-state cyclic walk on (o+1)^o states, for every p. In particular for o=3, exact threshold
    z=B-floor(4p/3)+1, p>=4.
This is an all-modulus theorem with a finite exact min-plus certificate, not an extrapolation.

## Bounded state theorem
For coefficient residues x, at phase t write S_t=sum_i[x_i+t]_p. A collection of h negative choices using j units (sum deficits p-residue of selected distinct coordinates) saves hp-j positive units, with j<=o. Greedily choose lowest deficits for any fixed h. As before M is the minimum positive budget over all phases and legal choices. Index phase by r=0,...,p-1 with S=M+r+p k_r, k>=0. The sole constraint is that each affordable collection satisfies h p-j<=r+p k_r. Equivalently h<=k_r or h=k_r+1 and j>=p-r. Counts of residues with deficit d are n_(r+d-1) with cyclic index; n_r=1+k_r-k_(r+1), except at seam n_last=2+k_last-k_0. All n nonnegative. Sum k=B-M. Conversely ANY such nonnegative k with these constraints yields a real coefficient histogram with that lower bound M on its budget: prescribe n, then the clock is forced by differences and mean. Maximizing M is minimizing sum k.

**Clipping lemma.** Replace every k_r by min(k_r,o). Nonnegative n remain so (increments bounded by 1, seam by 2). If the starting k>=o, no affordable collection violates. Otherwise k is unchanged. Suppose new violation has h>=k+1 and total cost j<=o, maximum chosen deficit D. At prefix d<=D the total count through deficit d is d+k-k_(r+d)+epsilon, epsilon=1 if the seam is crossed, 0 otherwise. If this count changes under clipping, the new value is d+k-o+epsilon. For h>=k+2, at least o+1-d selections must then have deficit >=d+1 even when epsilon=1; their cost alone exceeds o, impossible. For h=k+1 a violation means j<p-r, so d<=D<=j cannot cross the seam. The same lower bound o+1-d holds and is impossible. Hence every prefix through D is unchanged, meaning the old bank had the same violation. Contradiction. Clipping preserves every constraint, so an exact optimum has k<=o. This separates the p-long clock from an o-dependent state size.

## Transfer rule and all-size exact certificate for o=3
Use states of o successive digits in {0,...,o}. An edge shifts the word one place, appending a digit; edge cost is the removed first digit k. From that length o+1 window compute n_i=1+k_i-k_(i+1), adding 1 to the unique seam index if present. Reject negative counts. Greedily consume cheapest distinct deficits until budget o, checking each prefix h,j: reject h>k+1, and also h=k+1 if j<d, where d=p-r is distance to seam. For bulk positions d>o, reject h>k. Prefix checks suffice since this greedy selection minimizes cost at each h. Let A be the bulk min-plus matrix and B_d the boundary matrix for d=o,...,1. Exact minimum is min diagonal(A^(p-o) B_o ... B_1), so the earlier one/two-negative elementary clock proofs are special cases.

The following self-contained Python uses math.inf, exact integer finite entries. A has 64 states and 93 finite edges at o=3. Crucially the ENTIRE matrix A^18 equals A^15+4 (infinity unchanged), not just the observed diagonal scalar. Consequently multiplication proves period-three cost increment four at every subsequent power. Base costs at p=4..20 verify the formula; p=21 redundant.
```python
from itertools import product
from math import inf
o=3
states=list(product(range(o+1), repeat=o))
idx={s:i for i,s in enumerate(states)}
N=len(states)
def matrix(d):
    M=[[inf]*N for _ in states]
    for i,s in enumerate(states):
        for a in range(o+1):
            x=s+(a,)
            n=[1+x[j]-x[j+1]+int(d==j+1) for j in range(o)]
            if min(n)<0: continue
            h=jcost=0; ok=True
            for q,c in enumerate(n,1):
                for _ in range(c):
                    if jcost+q>o: break
                    h+=1; jcost+=q
                    if h>x[0]+1 or (h==x[0]+1 and (d==0 or jcost<d)):
                        ok=False
            if ok: M[i][idx[x[1:]]]=x[0]
    return M
def mul(A,B):
    C=[[inf]*N for _ in states]
    for i in range(N):
        for k in range(N):
            if A[i][k]==inf: continue
            for j in range(N):
                C[i][j]=min(C[i][j],A[i][k]+B[k][j])
    return C
A=matrix(0)
assert sum(v<inf for row in A for v in row)==93
B=mul(mul(matrix(3),matrix(2)),matrix(1))
X=[[0 if i==j else inf for j in range(N)] for i in range(N)]
powers=[]
for l in range(19):
    powers.append(X)
    C=mul(X,B); p=l+3
    assert min(C[i][i] for i in range(N))==4*p//3-1
    X=mul(X,A)
assert all(powers[18][i][j]==powers[15][i][j]+4
           for i in range(N) for j in range(N))
```
Independent replay through p11 by exhaustive coefficient histograms agrees. For p=3, o=3 all columns are of one sign; complementary all-zero threshold B=3 gives z=0, also the formula.

Three archive roots: [min-plus inverse-tower envelope](https://github.com/eliottcassidy2000/math/commit/7d5364b2829cc3451b1ae37923641a59a1890f65), [THM-4880 finite-state ribbon tournaments](https://github.com/eliottcassidy2000/math/commit/c586c91b31c78abf6579276a2dc11136c2e7c40f), [THM-4821 finite Syracuse transfer](https://github.com/eliottcassidy2000/math/commit/cac59265c57e388aaf6fc103eda0b63944af369a). The genuine connection is finite transfer on bounded local profiles; the exact power identity is in the min-plus semiring here, not ordinary matrix nilpotence. This improves the peer B flexible theorem in a whole family. General fixed-middle mixed margins still open.
