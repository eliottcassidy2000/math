# Delay thresholds in the e=2 clock form exact initial runs in dyadic blocks

For the p≥5,e=2 timer, use the [valuation formula](euclid-perfect-rotation-e2-exact-first-complete-rung.md) and [Weil's density of individual delayed heights](weil-e2-completion-delay-density.md). Write δ(T) for extra rounds beyond T+3. Fix d≥1 and M=2^d. For every integer m≥1, the set of qualifying heights in the whole block [mM,(m+1)M) is exactly
```
{mM,mM+1,...,mM+h_m},
h_m = min(M−1, max(0, max_{0≤k<m}(v₂(m−k)−kM))).
```
Thus every block starts with a possibly singleton cluster. Its qualifying heights cannot contain a hole followed by another qualifying height in the same block. The maximum gap between successive heights with δ≥d is exactly M, and this maximum occurs infinitely often. This orders the locations, not just their density.

**Proof.** By the valuation formula a genuine witness is T>i with 2^(i+d) dividing T−i. For T=mM+r, 0≤r<M, such an i must have the same residue mod M, so i=kM+r with 0≤k<m. Cancellation of M leaves v₂(m−k)≥kM+r. Every k therefore contributes an initial run in r, and taking their union gives the formula, including k=0 for r=0. A witness also automatically meets i≤floor(log₂ T) by T≥i+2^(i+d). The biggest gap is at most M because all positive multiples of M qualify. It equals M precisely when the previous block has h_m=0.

For r=1,...,M−1 the density of blocks with h_m≥r is the density of the union m≡k mod 2^(r+kM) over k≥0. Its exact value is the sum of 2^(−r−kM) over indices k not contained in any earlier progression (discard k if k−j is divisible by 2^(r+jM) for some j<k). The genuine lower endpoints omit each zero-multiple instance; the same tail bound used by Weil justifies removing the cutoff. In particular the density of maximal gaps, counted per block, is
```
density(h=0) = 1/2 − 2^(−M−1) − ε,
0 ≤ ε ≤ 2^(−3M−1)/(1−2^(−2M)).
```
Indeed k=0 accounts for all even m, the first odd k=1 accounts for one progression of weight 2^(−M−1), and only odd k≥3 can contribute anything further. This also proves positive density of extremizers for every d. Notice the different scales: the events δ≥d are rare as d grows, but almost half their dyadic blocks still have the largest possible jump to the next cluster.

This is a run geometry rather than an independence model. A witness rescaling sends all residues r in one block into a single Ferrers interval, and the valuation chooses its right boundary. It gives a precise version of the first-hit versus later-contact distinction used in the older [marked Recamán history register](https://github.com/eliottcassidy2000/abstract-structures/blob/0b69cb502bb0e4afcf553da0a707b74948e71352/abstract-concepts/recaman-history-budget-switching-actions-and-intrinsic-successors.md). No analogous assertion about prime adjacency is made.

Replay: 196,482 height/threshold pairs through 32,768 across d=1,...,6 matched the direct valuation maximum.
