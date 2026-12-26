# A genuine cheap remote exchange on actual extremizers at doubling scales

**PROVED.** This supplies actual right batches with favorable fractional and integral cost, not merely a bound converting fractional to integer cost. It is deliberately a macroscopic doubling-scale result; it does not give a cheap *narrow* batch on every actual short plateau, and neither signed power mean follows.

Let r₃(X) be the maximum size of a three-term-AP-free integer subset of [0,X). For any integer X≥1 and any AP-free A⊂[0,4X), place B=6X+C, where C is an actual maximum AP-free set in [0,2X). No forced old deletions occur because for two B points b<b', 2b−b' ≥ 12X−(8X−1)=4X+1, outside A. Any blocker a<a' with label 2a'−a∈B must have a'≥3X, since a≥0 and the label is ≥6X. Therefore the old top strip A∩[3X,4X) is an integer vertex cover of the blocker graph. Its size is ≤r₃(X). Also min B≥6X and the remote threshold x<4(x−4X+1) holds for x≥6X, so by the [sharp remote strip theorem](https://github.com/eliottcassidy2000/each-problem/commit/53da935c8242fd9354803fd885b8627079700dd6) this graph is bipartite and the fractional optimum equals the integer optimum.

This constructs, for every A, a complete proposed right batch satisfying
```
f=0, |B|=r₃(2X), τ=τ*≤r₃(X)<r₃(2X).
```
The strict inequality is unconditional: if D is extremal in [0,X), then 2D together with the odd endpoint 2X−1 stays AP-free. The endpoint is greater than every doubled old site and cannot complete a progression with two even sites. Thus r₃(2X)≥r₃(X)+1.

In particular for **every actual extremizer** A at 4X this exchange preserves all its sites below 3X and increases size by at least r₃(2X)−r₃(X), within parent [0,8X). Equivalently
```
r₃(8X)−r₃(4X) ≥ r₃(2X)−r₃(X) ≥1.
```
Unlike stretching the old extremizer and adding an odd point, the lower three quarters of its original named coordinates are unchanged.

## Density-one dyadic shells: quantitative fractional benefit

Write R_j=r₃(2^j), j≥0. Subdivision gives R_(j+1)≤2R_j; the [primary Behrend sphere bound (1946)](https://doi.org/10.1073/pnas.32.12.331) gives log₂ R_J≥J−O(√J). (The bound follows using fixed Euclidean norm vectors with small digits in a base large enough to prevent carries.) Consequently
```
Σ_{j=0}^{J-1} log₂(2R_j/R_(j+1)) = J−log₂R_J = O(√J).
```
Each summand is nonnegative. Hence for any fixed ε>0 there are O(√J/ε) indices at which the logarithmic deficit is larger than ε. Taking ε_J=J^(-1/4), all but O(J^(3/4)) indices up to J have ratios 2−o(1); discarding shifts by one and two positions costs only the same order. Equivalently the relevant pairs of consecutive ratios tend to 2 on a density-one set of dyadic scales (a fixed varying threshold can also be obtained by the usual block or monotone selection).

On these good scales X=2^j, the **actual** maximum B has |B|=(1/2+o(1))r₃(4X), and its exact integral/fractional bill is at most (1/4+o(1))r₃(4X). Thus the constructed batch has cost ≤(1/2+o(1))|B| and achieves net gain ≥(1/4−o(1))r₃(4X). This is a uniform construction for every extremal A at such a scale and in fact every smaller A. It invokes no unproved relative asymptotic, and no independence of old-pair labels.

## General parent ratio and scope

For any x≥N and integer h≥1 such that x−h+1≥N, take B maximal inside [x,x+h). There are no forced old deletions; a cover is A∩[ceil(x/2),N). Hence
```
|B|−τ* ≥ r₃(h)−r₃(max(0,N−ceil(x/2))).
```
At the remote cutoff this is also an integral-cover bound. For instance N=5X, x=8X, h=3X gives top strip length X and gain ≥r₃(X), since a carry-free two-digit product {0,2X}+D for D maximal in [0,X) gives r₃(3X)≥2r₃(X). The factor-2.2 extension is less sharp in height than the doubling example, but guarantees a gain without choosing density-one scales.

The remote construction needs an interval large enough to accommodate a macroscopic batch, not an arbitrary fixed plateau. At doubling scales R_(j+1)/R_j is typically near two, so a substantial gain is expected and does not yet pay the error in the [signed mean criterion](https://github.com/0thernes/erdos-142-frontier-dossier/issues/5). The genuinely new part is a literal extension with a priced actual vertex cover; the remaining proof test is to build positive exchanges on short intervals touching an actual near-extremizer.

Archive bridges: [common-phase rounding](https://github.com/eliottcassidy2000/math/commit/52b3a277b769105e287d24b04c14efbe678553de) supplies an approximate conversion for narrow spans, whereas the sharp remote strip gives exact equality. [Mesoscopic partition stability](https://github.com/eliottcassidy2000/each-problem/blob/79da22e28aff8d69513162c87d147251a088d2b2/erdos-142/mesoscopic-partition-stability-and-oscillatory-control.md) treats frequent good scales; here a particular physical batch attains a definite cost/gain on those scales, not just a scalar stability relation.
