# Many apexes on a binary rim: connectivity of the hub graph is the extra bit

Extend [Euler's exact bipyramid calculation](https://github.com/eliottcassidy2000/math/blob/dd2dae4ff731394e5aa730c5f17001a695d245dc/research/graphic-charge-bipyramid-exact-dimension.md). Let C_v be a rim cycle, v≥3, and let H be an arbitrary graph on s≥2 hubs. Join each hub to every rim vertex, retaining all edges of H. In characteristic two define
```
r₀=ceil(log₂ v)+1_(H is connected),
D=r₀+s−1.
```
The sharp charge degree is at most D, and is **exactly D whenever v≥D+1**. It is also exactly D at every v when H is complete. Thus for every fixed hub count and sufficiently large rim, the arrangement of hub edges affects the sharp degree only through one bit: whether H is connected. The result allows arbitrary H and does not assert planarity for many apexes.

## Upper construction

In a rim coordinate bank of dimension r₀, choose charges whose proper cyclic interval sums are nonzero. If H is disconnected, use v distinct cyclic prefix labels and close at zero. If H is connected, give the rim a nonzero total T using the [sharp wheel construction](https://github.com/eliottcassidy2000/math/blob/45edc5cbe90ec12945b29c896b1d3041ad584fa0/research/tournament-wheel-charge-degree-one-interior-vertex.md). In a disjoint bank of s−1 coordinates give the first s−1 hubs independent basis vectors and the final hub their sum. Every proper nonempty hub subset now has nonzero projection. Compensate T in the rim coordinates at the final hub.

A bond splitting the hubs is detected by the second bank. If all hubs are on one side, the other side is a proper cyclic interval, or the entire rim. For a proper interval a remaining rim vertex connects all hubs regardless of H, so these are always bonds and are detected by the rim bank. For the entire rim, the opposite side is H; this is a bond exactly in the connected case, precisely when T was required to be nonzero.

## Lower bound, including the only needed amount of redundancy

Let R be the binary span of the v rim charges, say of dimension r. The rim bond tests above require r≥r₀. If v−r≥2, every element of R has at least four subset representations among rim sites, since the linear map from F₂^v has kernel of dimension v−r. Discard the empty and full subset, and each element still has a proper nonempty representation. Now any proper nonempty hub split can be combined with any proper nonempty rim split to give a bond: each shore contains at least one hub and one rim vertex, so both are connected using cross links only. Therefore every proper nonempty hub charge sum must remain nonzero modulo R, or a rim subset would cancel it. The total hub projection is zero and the first s−1 hub charges are linearly independent in this binary quotient. This needs at least s−1 dimensions outside R.

Consequently either the total degree is at least D or r≥v−1. The latter also implies degree at least D when v≥D+1. If H is complete, every nonempty proper hub split already has both hub shores connected, so *any* rim split, including empty and full, is allowed. Binary subset sums then cover R without a redundancy assumption, proving exactness for all v in that case. With two hubs each side of a hub split is a singleton and the same stronger argument works even for disconnected H, recovering Euler's result. For general H the theorem does not claim sharpness when v≤D and H is not complete.

The [Petersen contraction](https://github.com/eliottcassidy2000/math/blob/6f4831b8a563e62776a2df06dd614be02a1b1205/research/petersen-sparse-charge-all-characteristics-minor-bound.md) illustrates why exact named lift directions are stronger than a minor count; the [signed-cycle integral seam](https://github.com/eliottcassidy2000/math/blob/6f6bbfa2df5c84e50b3bd1ef48290dec2787bf9f/research/koizumi-cycle-both-seams-full-integral-smith-law.md) keeps the single closing bit separate from independent free directions; and [Shannon's physical cut code](https://github.com/eliottcassidy2000/math/blob/cef60d50c6af48194603be2f46def17d733f0a67/research/koizumi-cycle-smith-physical-complete-graph-cut-code.md) motivates distinguishing how many realizations of a read are available from the rank alone. Here two redundant rim bits are enough to delete both unphysical endpoint choices in every fiber. This is a finite rank theorem, not global Frobenius descent.
