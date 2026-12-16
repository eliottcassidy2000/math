# Sharp sparse-veto probability for every unpinned hole count

Extend the [two-hole random-head law](https://github.com/eliottcassidy2000/math/blob/3bbaea3d3dc129bc065085fa23976095f7f278fd/research/gilbreath-random-fringe-sharp-sparse-veto-law.md). Fix an ordered head of length s, a suffix of missing tail labels, and a mask of named zero deficits. Remove the holes filled permanently by those zeros. Among the n remaining nonzero slots, let H be the set of unpinned holes, |H|=h≥2. Choose those n deficits independently and uniformly in F_p^*. In this model the slots outside H are all earlier than every hole: inside the suffix, a slot not in H has been removed by the zero mask.

For sufficiently large p in terms of s alone, the probability that **any** unit multiplier is vetoed is
```
R(n,h)/(p−1)^(h−1) + O_s(p^(−h)),
R(n,h)= Σ_{j=0}^h (−1)^j binom(h,j) (n−j)_(h−j),
```
where (n)_h is the falling factorial. The chance of two or more distinct vetoed slopes is O_s(p^(−h)). If n=h, at most one slope can be vetoed for any head, not just with high probability. For instance the leading numerator for three unpinned holes is `n³−6n²+14n−13` (in particular 2 when n=3, the two derangements).

**One slope.** Each hole needs a different donor slot, and the donor cannot be its own index because its deficit is nonzero. Inclusion-exclusion on these h forbidden diagonal matches gives exactly R(n,h) possible injection patterns. For a fixed slope each pattern pins h independently sampled deficits. Distinct feasible patterns for that slope either conflict or pin at least h+1 slots: if they used the same slots, any differently matched hole demands a different deficit there. Thus summing over p−1 slopes gives the displayed first moment up to O_s(p^(−h)).

**Two slopes.** First prove they cannot use the same donor set S. At each donor i, the equations `k(i−r_i)=k′(i−r′_i)` hold, where r and r′ are permutations of H. Summing gives `(k−k′)(ΣS−ΣH)=0`. If S≠H, its sum is strictly smaller (every replacement is earlier), so for p>s² the modular sum cannot vanish. If S=H, put t=k/k′≠1. Then r′=(1−t)i+t r. The three vectors i,r,r′ have equal sums of coordinate squares. Expanding gives `t(1−t) Σ(i−r_i)²=0` up to sign. The sum is a positive integer bounded by s³, since all donors avoid their own holes. For p>s³ this is impossible. Thus the support cannot be reused.

Now for disjoint donor sets the pair costs O_s(p²/(p−1)^(2h))=O_s(p^(−h)). For overlapping supports of size j between 1 and h−1, one shared slot fixes k′/k; there are O(p) possible slope pairs, and 2h−j deficits must be pinned. The total is O_s(p^(1−2h+j))=O_s(p^(−h)). A finite union over assignments completes the pair bound. Bonferroni with the first moment gives the probability. When n=h, the same-set obstruction leaves no pair at all.

This is a random modular-head theorem, not a probability law for the fixed Gilbreath head or for consecutive primes. Compare [all named zero-mask extrema](https://github.com/eliottcassidy2000/math/blob/bd113c2b0412aa74da6132e95cace4a529a6083c/research/gilbreath-six-head-all-zero-deficit-masks.md), [the common-start Pareto census](https://github.com/eliottcassidy2000/math/blob/05f98d480f2c28cdb34375a9aa940a5d95e85e08/research/gilbreath-shift-thirty-common-start-cap73-pareto.md), and [matched buffers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/staircase-moments/locked-components-and-matchable-buffers.md). They separate a named assignment from its aggregate coverage.
