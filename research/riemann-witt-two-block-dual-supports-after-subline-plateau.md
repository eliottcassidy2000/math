# All supports immediately after the two-block dual subline plateau

For the affine four-dimensional two-block code C=span{1,x,x^Q,x^(Q+1)} evaluated on F_(Q²), write n=Q² and take Q≥3. The [cross-ratio characterization of four pins](https://github.com/eliottcassidy2000/math/blob/9ef4079a4db3e7c080c5065349377e024d01fa6e/research/ramanujan-witt-two-block-four-pins-inversive-plane.md) and the [initial dual plateau](https://github.com/eliottcassidy2000/math/blob/eae52c89a98ece8ad0e2e074af21a760352fcd9d/research/witt-hasse-dual-weight-plateau-and-unique-subline-supports.md) have an exact complement right after the plateau:

* At dual dimension j=Q−1 the minimum support is **Q+3**, and **every** (Q+3)-set supports exactly one such subspace. More generally for all Q−1≤j≤n−4, the minimum is j+4, with exactly binom(n,j+4) minimizers.
* At the preceding dual dimension j=Q−2, the exact number of subspaces one site above the minimum, namely with support Q+2, is
```
binom(n,Q+2) − Q²(Q−1)(n−Q−1).
```
They are indexed by precisely the (Q+2)-sets not containing a full affine subfield circle. This is a *support* count: a set consisting of a circle plus one extra coordinate does define a nullspace, but the extra coordinate in it is forced to vanish.

## Proof

For a site set S, the space of relations supported inside S is the kernel of the four evaluation rows and has dimension |S|−rank(S). A particular coordinate is in the union of supports of that entire kernel iff deleting the coordinate does not lower rank. Indeed a coordinate is forced to zero in every relation precisely when its evaluation column is not in the span of the others. This distinguishes an allowed indexing set from the actual support of its kernel, as in the [marked empty-fiber distinction](https://github.com/eliottcassidy2000/math/blob/main/research/riemann-hasse-two-center-extremal-loss-inverse-and-flat-threshold.md) between observing a collection and observing which original marks account for the effect.

Every set of at least Q+2 sites has rank four. To see this, any three sites are independent; if adding every other point kept rank three, the cross-ratio test would put every point on the same projective subfield line. Such a line has at most Q+1 affine sites. Accordingly every set of size ≥Q+3 stays rank four after any one deletion, and its entire kernel has exactly that support. Conversely the earlier subline plateau and rank-four assertion show that j≥Q−1 independent relations cannot fit on fewer than j+4 sites: on ≤Q+1 sites, rank at least three gives nullity at most Q−2 (with the trivial smaller cases understood), while ≥Q+2 sites already have rank four.

For |S|=Q+2 the dimension of its kernel is Q−2, and a coordinate is forced zero precisely if the remaining Q+1 sites form a circle not containing infinity. The circles in the affine model are the norm circles of nonzero radius, counted by Q²(Q−1). Two distinct such circles meet in at most two points because three points determine a unique projective subline. For Q≥3 their union has size at least 2Q>Q+2, so every excluded S is counted just once as a circle plus one extra point. All remaining S are full supports of their unique kernels. For Q=4 this gives 7,568 six-site supports at dual dimension two and 11,440 seven-site minimizers at dual dimension three.

The counts concern a single local affine fiber, not a global or cross-prime comparison.
