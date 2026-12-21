# Several fixed marks: an exact dyadic norm-rank and lift census

[Neményi's X-evaluation payoff](https://github.com/eliottcassidy2000/math/blob/fc10a226a275850e8391b0b5a6373022bf239abe/research/nemenyi-automorphism-tower-x-gauge-norm-rank-by-jordan-depth.md) extends to an arbitrary binary output register W and any subspace S of fixed input marks. The sharp gain is a count of pairs of Jordan lengths, and also gives the exact ratio of successful lifts with and without fixing all marked values.

Let the middle map have order q a power of two, and write D=R−I on the bank B and N=A−I on W, so D^q=N^q=0. The correction module is K=Hom(B,W). Fix a subspace S≤ker D, and let K₀ be the maps zero on S. Assume we have chosen a lift whose q-th power correction h vanishes on S. (In the original tower the X-fixed representative has this property.) The successful corrections are those whose cyclic norm is h; its sign is irrelevant over F₂.

For an input Jordan block of length l, write the correction's top output as
```
Norm(f)(top) = Σ_(i=0)^(l−1) N^(q−1−i) f(D^i top).
```
This is the upper-right block in the q-th power of [N f;0 D], where f denotes the off-diagonal increment. If corrections are instead parametrized by (I+f)diag(A,R), replace f in the displayed formula by fR; this bijection preserves K₀ since R fixes S pointwise. On an unmarked block all top outputs im N^(q−l) occur: just choose the value on the bottom vector. On a block with bottom in S, requiring f to kill that bottom gives im N^(q−l+1), also exact. In the unrestricted K, requiring the *norm output* to kill that bottom instead gives im N^(q−l)∩ker N^(l−1). Values on other vectors in the chain follow by applying N.

A Jordan basis can be adapted to S. The filtration Soc_j=ker D∩im D^(j−1) is spanned by the bottoms of blocks of length at least j. Choose a basis of S adapted to its intersections with this flag and extend it to a flag basis of the socle. Each new bottom of height j lifts to a length-j chain; the chains together are independent because their bottoms form a basis and their lengths sum to dim B. Thus the number of marked bottoms of length j is dim(S∩Soc_j)−dim(S∩Soc_(j+1)).

In one output block of length r, the difference in ranks between an unrestricted norm that vanishes on S and the norm of a correction vanishing on S is one precisely when
```
q−l < r < q,
```
for a marked input block of length l. Indeed the one extra possible generator at depth q−l survives only when r>q−l, and is killed by N^(l−1) precisely when r<q. Other blocks contribute no gain. Summing gives the total extra rank g. For W fixed pointwise r=1 this allows precisely full input blocks at q≥2. For a sheared two-plane r=2 it allows the last two block lengths at q≥4 and none at q=2.

If h can already be removed by a correction in K₀, the number of unrestricted successful corrections divided by the number fixing S equals 2^(dim(S)·dim(W)−g), provided the full norm is zero on S for every input. Without that proviso, subtract also the rank of the norm restricted as an output on S: one bit for each output Jordan block of full length r=q per marked bottom. Indeed only unrestricted corrections whose norms vanish on S are eligible, imposing exactly those independent linear constraints. If h is outside the restricted image but inside the unrestricted image, there are no successful lifts fixing the marks and the unrestricted count is still the appropriate kernel size. These are conditional marked linear results, not assertions that a particular obstruction occurs in the actual tower.
