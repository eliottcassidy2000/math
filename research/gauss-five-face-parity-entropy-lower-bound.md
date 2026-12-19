# Universal five-face repair needs more than half as many parity rows as coordinates

This improves the universal lower bound in [Erdős's pairwise-XOR compiler](./erdos-five-face-integral-marks-xor-turan-repair.md) and [Hardy's three-block obstruction](./hardy-five-face-universal-linear-parity-budget.md). Only the appended rows are counted; each appended row is a parity of the original r binary coordinates. The claim is not for arbitrary integer-valued rows or two-sided gluing.

**Result.** For all sufficiently large r, at least 0.509r appended parity rows are necessary to repair every binary affinely independent five-face at every prime. In particular a universal bank with r/2 appended rows fails for sufficiently large r.

## A finite criterion

Let A have k binary parity rows. We will build three nonempty pairwise disjoint column subsets with XOR zero and leave a fourth singleton outside them. Assign those four supports the four nonzero coordinate types of the exceptional pentad: a coordinate of type i is zero on exceptional vertex 0 and all nonexceptional vertices except i, and is therefore one on the other three. Coordinates not used are zero. All four types occur, so the pentad is affinely independent over F₂. Each added parity row is odd on at most one of the four supports, hence its pentad read has weight zero or three after recentering, and does not break the characteristic-three dependency. This is precisely Hardy's obstruction; the improvement is a better way to find short null supports without reserving k+1 positions for each.

On any N available coordinates, if
```
Σ_(j=0)^s binom(N,j) > 2^k,
```
two distinct sets of at most s coordinates share a syndrome. Their symmetric difference is a nonempty zero-XOR subset of size at most 2s. Remove it before applying the test again. Hence given integers s₁,s₂ a sufficient failure criterion is the displayed inequality for (N,s)=(r,s₁) and (r−2s₁,s₂), together with r−2s₁−2s₂≥k+2. The last inequality supplies k+1 available columns for an elementary third dependence and leaves an unused singleton.

## Entropy choice

Set s₁=floor(0.1132r), s₂=floor(0.1318r). Put H₂(u)=−u log₂(u)−(1−u)log₂(1−u). By the elementary Stirling estimate for a single binomial term, the two ball exponents divided by r are bounded below asymptotically by
```
H₂(0.1132) > 0.50949,
0.7736 H₂(0.1318/0.7736) > 0.50945 .
```
Both beat 0.509. After both removals, at least 0.5100r coordinates remain. Thus the finite criterion holds if k≤0.509r and r is sufficiently large. This improves the lower bound from r/3 while leaving the known linear upper bound and the exact asymptotic coefficient open.
