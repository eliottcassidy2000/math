# A second-moment lower bound for the small prime at the Fermat quotient ceiling

At **68,400 wrong replies**, any distinct-slot quotient bank retaining the original 21 small slots requires at least **159 total small-prime slots**, even with every large slot available. With the three large omissions `0,257,95373` fixed, it requires at least **163**. This improves the preceding [158 and 162 cut-count bounds](https://github.com/eliottcassidy2000/math/blob/40612e3fb7461e18737447a2c1740c432e003cee/research/fermat_mixed_ceiling_small_rail_158_213_20261214.md) by one each. This is about full recovery of the quotient, not ordinary Fermat primality or full-phase decoding.

## Those many near-ties cannot occur

There are 198,450 small-prime phase pairs across opposite CRT residues, 315² at each of (0,2) and (1,3). The required minimum distance on those pairs is 79 if the large bank is complete, or 81 with the three omissions. This is the [exact CRT rectangular handoff](https://github.com/eliottcassidy2000/abstract-structures/blob/c9e4bf1f9a2d21c1f43d11193043f9bc74aabb5d/abstract-concepts/fermat-phase-quotient/crt-residue-rectangular-handoff.md), not an average over large labels. At candidate lengths m=158 and m=162 respectively, that distance is exactly m/2. Let d_e be the distance on an opposite pair e and h_e=m−2d_e its signed correlation. Thus every h_e lies in [−m,0].

The exact distinct-column cut total supplies a sharp bound on the *surplus* `sum_e(d_e−m/2)`: at most 43,356 for m=158, and 44,460 for m=162. These are computed by keeping the mandatory slot costs and taking the highest remaining individual cuts. For nonpositive h_e, pointwise h_e²≤−m h_e. Hence the square sum of correlations satisfies
```
sum_e h_e² <= 2*m*surplus <= 88920*m
```
in both cases. The sign restriction is crucial; a first-moment cut bound by itself does not rule out these budgets.

## A certified Gram floor for the physical columns

For site i and slot k let σ_i(k) be its ±1 answer. Regard slot k as a column on the opposite-pair set, with entry σ_i(k)σ_j(k). Let G be the 2521-by-2521 Gram matrix of these columns. It is efficient to produce G without storing 198,450 rows: let C_r be the 315-by-2521 signed answer matrix at residue r, and K_r=C_r^T C_r. Then
```
G = K_0 ⊙ K_2 + K_1 ⊙ K_3
```
where ⊙ multiplies entries separately. For the indicator x of a retained bank, the squared correlation total is precisely x^T G x.

The replay certifies `G >= 89996 I`. Cholesky only **proposes** a factor for `G−90000I`. The factor is rounded to an integer matrix R with scale 65536, and we directly check the scaled residual `(G−90000I)*65536²−RR^T`. Its maximum absolute row sum is 14,137,018,151, less than 4·65536². Therefore its symmetric operator norm is below 4·65536², and the resulting Gram floor follows. The rounded matrix products and residual sums stay within the exact integer range of binary64, as checked below; none of the proof relies on accepting a floating-point eigenvalue estimate.

It follows that `sum h_e² >= 89996*||x||²=89996*m`, contradicting the stated first-moment implication at both lengths. A smaller feasible bank could be padded to the excluded length with distinct physical slots; hence all smaller banks fail as well. The existing 213-slot witness yields 163–213 for the specified large-bank puncture.

The archive's [pair-shell two-trace certificate](https://github.com/eliottcassidy2000/math/blob/db82330d6a6f150f11d8dd1ce37e24024e6eabd0/research/fermat_clebsch_gewirtz_pair_shell_trace_gap_20261214.md) suggests the useful transfer: a marginal count can allow a near-saturated board, while a named second moment makes its attempted near-ties impossible.

## Replay (Python 3 and NumPy)

```python
import numpy as np
P=2521
square=np.zeros(P,dtype=np.int8)
square[(np.arange(P,dtype=np.int64)**2)%P]=1
Z=np.zeros((1260,P),dtype=np.float64)
K=np.arange(P,dtype=np.int64)
for t in range(1260):
 n=t+8
 a=pow(2,pow(2,n-1,1260),P)
 C=pow(2,2*n+3,P)
 x=(a+1+C*K)%P
 Z[t]=1-2*square[(x*x-a*a-1)%P]
Gs=[Z[i::4].T@Z[i::4] for i in range(4)]
B=Gs[0]*Gs[2]+Gs[1]*Gs[3]
del Gs
print("diagonal",B.diagonal().min(),B.diagonal().max(),flush=True)
cut=90000
B.flat[::P+1]-=cut
L=np.linalg.cholesky(B)
M=np.rint(L*65536)
del L
S=65536**2
maxnorm=0.0
maxabs=0.0
for a in range(0,P,128):
 R=B[a:a+128]*S-M[a:a+128]@M.T
 maxabs=max(maxabs,float(np.max(np.abs(R))))
 maxnorm=max(maxnorm,float(np.max(np.sum(np.abs(R),axis=1))))
print("minimum factor diagonal",M.diagonal().min(),"residual max",maxabs,"scaled row sum",maxnorm,"denominator",S,flush=True)
assert np.max(np.sum(M*M,axis=1))<2**52
assert maxnorm<2**53
assert maxnorm<4*S
assert np.max(np.abs(B))*S+np.max(np.sum(M*M,axis=1))<2**53

old=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961]
ones=[np.sum((1-Z[i::4])/2,axis=0).astype(np.int64) for i in range(4)]
a,b,c,d=ones
w=315*(a+b+c+d)-2*(a*c+b*d)
reserve=int(np.sum(w[old]))
available=sorted((int(x) for j,x in enumerate(w) if j not in old),reverse=True)
excess=[reserve+sum(available[:m-len(old)])-198450*t for m,t in [(158,79),(162,81)]]
assert reserve==2084381 and excess==[43356,44460]
assert cut-4>2*max(excess)
print("cut surpluses",excess,"certified Gram floor",cut-4)

```
