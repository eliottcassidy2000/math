# Multiple pair flips still cannot beat the star at t=e−1

For e≥32, in the sufficiently large high-girth e-regular bank, set t=e−1 and erase e first-bank reports, leaving the surviving transcript clean. The exact worst simultaneous finishing batch is **e²+1**, attained by the pendant matching of an e-vertex star corona. This extends [Euler's diagonal t=e result](https://github.com/eliottcassidy2000/math/blob/3dc29ba5c598ec785c8355aa3c0522c26eb12c85/research/dark-circle-clean-erasures-diagonal-star-pair-candidates.md) below the diagonal. Adjacent-pair candidates are no longer necessarily unique.

## All placements with a pair candidate

A plausible flip has original cut at most t+e=2e−1, so the smaller shore is a forest. Its only possibilities are a singleton or a live-or-erased adjacent pair in the bank: a disconnected pair already has boundary 2e, and a tree on three vertices has boundary 3e−4. A pair candidate cuts at least e−1 erased edges and leaves at most one unused lie. Its existence means there are at most e+3 erased endpoints: e−1 erased edges meet its two sites and the one leftover edge contributes at most two more sites. A pair with a nonendpoint x must have its other site y incident to at least e−1 erasures. There is at most one such y (two sites share at most one edge); x must be a live neighbor, and y has at most one. Consequently the union U of all varying labels has size m'≤e+4, and m'≥e+1 since the erased forest has e edges. For v∈U write a_v for its erased degree, possibly zero, and g_v for its degree in the original induced bank graph on U.

Take every fresh internal comparison on U, then supplement to degree at least max(t+a_v,t+2) using external references. This yields a simultaneous decoder even if many pairs survive:
- Base versus singleton has enough incidence, since the two residual allowances sum to t+a_v−1.
- Pair versus singleton differing at one site needs distance at most t+2, already guaranteed. These and base versus singleton exhaust the one-site differences.
- For a symmetric difference of r=2,3,4 labels the distance is at least r(t+2)−r(r−1)≥2t+1. This suffices even if both candidates retained t lies.

Since m'−1≥e, each exterior deficit is at most a_v+1+g_v. Thus the total cost is at most binom(e+4,2)+5e+10<e²+1 for e≥32, using the forest bound Σg_v≤2(m'−1).

## Placements with singleton alternatives only

The [capacitated matching law](./dark-circle-clean-clustered-erasure-bmatching.md) applies to this ledger unchanged. Use k=e−2, m=2e−j, K=k−j, c induced forest components, b_v=(K+2−g_v−a_v)_+, D=Σb_v. All the [uniform placement inequalities](./dark-circle-clean-erasures-uniform-star-through-e-plus-one.md) still apply numerically with e=k+2, once exact chord realization is repaired. Here is the sharper switch.

For K≥2, the forest inequality D≥(K−1)m+2c−j gives
```
D' ≥ 2K(K+1)−5 + (K−2)j+2c
```
for the even realization target D'=D or D−1. This exceeds K(K+1), enough for the Erdős–Gallai argument in the uniform proof. For a forbidden realization edge xy, the two avoidance sets have size at most K+1 apiece and include both x,y. Hence the union of excluded oriented edges is at most 2K(K+1)−2, not 2K(K+1): the two orientations of xy were each counted twice. If xy is not an isolated pair in the forest, one of its endpoints has g≥2, hence realization degree ≤K−1. This saves at least two more in the oriented count since that endpoint is in both avoidance sets. If c≥2, D'≥2K(K+1)−1 already suffices using the first saving. If c=1, xy cannot be an isolated pair, and D'≥2K(K+1)−3 suffices using both savings. Thus an allowed degree-preserving switch always exists. Restore one missing incidence in the odd case as before. For K=1 use the leaf matching bound with at most one extra chord; for K≤0 all chords fit.

With j=0 the previous forest inequality gives the same star maximum: in the low-leaf case the bound f(2e)+(k−1)e+1 is no higher than the star since e=k+2, and in the other case use the existing component penalty. The star still has only singleton candidates because e≥32 disjoint erased edges cannot all but one meet a pair. Its cost is f(2e)+ceil(((2k−1)e−k+1)/2)=e²+1.

For 1≤j<k, the continuous gap from the previous proof is j(e−k/2−5/2)−(k−1)/2. At j=1 it is exactly zero, so the ceiling keeps the bound non-strict; K=k−1≥2 and there is no extra chord. For j≥2 the gap is at least (e−3)/2>2, enough for rounding and the K=1 exception. For j≥k all chords fit and the elementary comparison (k+1)(k+2)<(2k−1)e−k+1 holds for k=e−2≥30. This proves the clean maximum; it does not address bank lies or all t<e−1.

## Cross-checks in the archive

- [Gilbreath's cap-14 apex split](./prime-run-cap-fourteen-gilbreath-apex-split.md) shows why one must keep the site configuration when a scalar threshold stops being sufficient. Here the new candidate type is actual adjacent pairs, not just a larger singleton allowance.
- [Ramified Habiro packets](../05-knowledge/results/hardy_habiro_norm_blind_ramified_kummer_packets_20261211.md) retain the information invisible to the total norm. In the chord switch it is actual overlap of exclusions, not separately maximal degrees, that restores the sharp count.
- [Rule 90 on Golay syndromes](./heraclitus_first_42_rule90_golay_centroid_clock.md) realizes a parity rule on an actual finite geometry. The analogous concrete check here is that candidate differences have support size at most four and every measured pair is fresh.
