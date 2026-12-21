# Exact phase loss just before a wheel prime is forced

This counts the surviving slope/phase pairs for the [tiled three-site meeting fibre](https://github.com/eliottcassidy2000/math/blob/7a6bb6b47c2e3cf87b66a64d9eae52712811fc89/research/weil-gilbreath-tiled-meeting-fibres-exact-active-prime-cutoff.md), rather than merely testing if at least one phase lives. Every phase here is safe for the whole candidate union, not one chosen tape.

For prime q≥5 and nonzero slope M modulo q, write a=1/3, b=(1+1/M)/3 in F_q. Set s=||a||_q, u=||b||_q, h=(q−1)/2 and δ=q−s−r, where r is the number of blocks and the norm is the least absolute cyclic representative. Translating the start and reversing each pair if necessary lets us replace {0,a,b,a+b} by {0,s,u,s+u}. Since s+u≤q−1, its gap multiset, counting zero gaps from duplicate starts, is exactly
```
min(s,u), |s−u|, min(s,u), q−s−u.
```
Thus the number of common starting residues is
```
g(u) = 2(min(s,u)−r)_+ + (|s−u|−r)_+ + (δ−u)_+ .
```
The affine rescalings used to convert back to prime phases are invertible and leave the count unchanged.

If r≥s, the first two terms vanish: |s−u|≤s because h≤2s. Hence a locally allowed active slope is exactly one with u<δ, and it has δ−u phases. This is a linear loss of phases factor by factor near the forced-prime cut. Since b runs over all residues except a as M varies through the nonzero residues, for δ≥1 the total number of active slope/phase pairs is
```
δ² − (δ−s)_+ .
```
For δ≤0 it is zero. In particular when δ=1, the mechanism is strict: the **only** active pair has M=−1 mod q and a unique starting residue. The slope M=0 is not counted here; if allowed, it has q−2 start residues because the half-offsets reduce to {0,1}. This is a square-count law with one explicitly deleted triangular slice, not just a forced divisibility threshold.

For arbitrary r, let F(t)=max(0,t) and T(t)=F(t)(F(t)+1)/2. Summing g over all cyclic norms, with multiplicity two except u=0 and excluding b=a, gives the closed total
```
2[3T(s−r) + 2(h−s)F(s−r) + T(h−s−r)
  + T(δ) − T(δ−h−1)] − g(0) − g(s).
```
Here the min and absolute-value terms are split at u=s, and the last term is summed over u=0,…,h. Direct modular enumeration checked all 64,728 triples (q,r,M), q prime from 5 through 97, 1≤r≤q and M≠0. It checked both the number of safe residues for each slope and the summed formula.

A safe wheel phase is not a consecutive-prime witness. The count retains one starting residue, not the selected prime at each varying site.
