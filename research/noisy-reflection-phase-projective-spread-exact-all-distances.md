# Exact noisy phase length beyond Reed–Solomon when q=2D

Extend the [finite-field noisy phase construction](https://github.com/eliottcassidy2000/math/blob/f202234ede4e80041157e934646f19dfbe0b1d58/research/noisy-reflection-phase-reed-solomon-sharp-budget.md). Retain all q disagreement coordinates, use phase bits of Boolean degree at most D≥2, and assume the invariant base is exact. For q=2D and any required phase distance d≥1 (e errors and u erasures require d=2e+u+1), the exact minimum number of phase bits is
```
k = d + ceil(d/2^D).
```
This includes distances beyond the maximum one-pass projective evaluation length.

Write Q=2^D. For each bit j consider the increment δ_j(v)=F_j(v,v)+F_j(0,v), which vanishes at v=0 and has degree at most D. By the [Boolean support lemma](https://github.com/eliottcassidy2000/math/blob/4ba2ee06f89c5a1eb02a5dbd774357a8c6530e02/research/path-mirror-low-degree-quantitative-aliases.md), its zero set has size at least 2^(q−D)=Q, so among the Q²−1 nonzero disagreements it misses at least Q−1. The remaining fraction is at most Q/(Q+1). Sum over the k bits: requiring distance at least d for each nonzero v yields kQ/(Q+1)≥d, exactly the desired lower bound. This holds even for phase changes which depend on the current point, because we only used x=0 versus x=v.

To attain it, view each disagreement as a vector in F_Q². The Q+1 projective one-dimensional subspaces partition nonzero disagreements. For each such line use a binary-linear projection to F_Q with that kernel, then apply the one-bit finite-field phase from the source. For every reference x it misses exactly the corresponding line, and its Boolean degree is at most D. Write d=aQ+b with 0≤b<Q. Take a full set of Q+1 evaluations a times. If b>0, add b+1 distinct evaluations once. The first group contributes exactly aQ to the distance of every pair; the second contributes at least b and uses just b+1 bits. Thus the count is exact. Copies are separate noisy reads, as allowed in the fixed-budget model.

For D=2, q=4 the formula is d+ceil(d/4). For example, two bad bits require distance five and seven phase reads; six cannot work. More generally the same support averaging gives k≥ceil(d(2^q−1)/(2^q−2^(q−D))) whenever q≥D, in addition to the punctured degree bound. When q=2D the projective partition is why the averaging bound is attained at every distance.
