# The minimum one-site trade for every even Mersenne exponent

Let m=2t≥4, A=2^t and N=A²−1. Consider two perfect binary packings of the unit pair clock which differ by exactly one replacement in at least one marked layer. Their least possible **total** replacement cost over all layers is

    2A−2      if t is odd,
    5A/2−2    if t is even.

The [formal first and second displacement tiers](https://github.com/eliottcassidy2000/math/blob/2f2c65b26c7d566134a85c73091aaabc04a387d3/research/weil-even-mersenne-single-replacement-two-exact-minima.md) give the candidate costs and their necessary displacements: ±A and ±A/2 or ±2A, respectively. The [movable-endpoint construction](https://github.com/eliottcassidy2000/math/blob/86468fbd4b6412726a03765598db22bb8db2e37a/research/cauchy-even-mersenne-full-packings-dyadic-window-criterion.md) realizes the required tier in each parity. The missing step was to rule out the first displacement when t is even **in any packing**, not just those in that construction.

## Contradiction on one named seam

Use endpoint registers G_i(s), in which a covered pair requires

    G_(i−1)(s) + G_i(s) + G_i(s+2^i) = 1.

Permute the layers by rotation and rescale the board so the single replacement is in layer 2t−1. Swap the two packings if necessary and translate so that their difference D in that layer is +1 at 0 and −1 at A. Write F for the first packing. At any marked coordinate D=+1 forces F=1 and D=−1 forces F=0.

Subtracting the recurrence propagates D backward by −(1+T^(2^i)). Just above the middle seam, the offsets have stride 2A and alternating sign factor (−1)^(t−1)=−1. In particular D_t(0)=−1 and D_t(A)=+1. Indeed the original two addresses do not coincide with any nonzero offset of stride 2A in this partial window.

Just below the seam, at i=t−1, the offsets are 0,A,…,(A−1)A. The two translated intervals cancel except at A−1 (sign +1) and A (sign −1); here the common sign is (−1)^t=+1. Consequently for i≤t−1 the only nonzero entries are

    D_i(A−1−j·2^(i+1)) =  (−1)^(t−1−i),
    D_i(A  −j·2^(i+1)) = −(−1)^(t−1−i),
    0 ≤ j < A/2^(i+1).

In particular D_0(1)=−1. The pair row (i,s)=(0,0) has F_(2t−1)(0)=1, forcing F_0(0)=0. From then on the value F_i(0) is 0 for even i and 1 for odd i, up through i=t−1:

* If i is odd, D_(i−1)(2^i)=+1. The pair row (i,2^i) forces F_i(2^i)=0. Given F_(i−1)(0)=0, row (i,0) now forces F_i(0)=1.
* If i is even and positive, F_(i−1)(0)=1 already forces F_i(0)=0.

At row (t,0), F_(t−1)(0)=1 and F_t(A)=1 both occur. This contradicts exact coverage. The entire contradiction uses only one marked chain and does not require a packing census.

The theorem gives exact costs **8,14,38,62,158** at exponents 4,6,8,10,12. In particular 30 is impossible on the 255-clock if any layer is to change only one progression. No assertion is made about smaller total trades for which every layer changes at least twice.

This uses the [local-update winding atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/archive-notes.md) to work on a named seam, the [same-address descent card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/archive-notes.md) to retain the same zero address under all updates, and the [period-versus-cokernel card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/archive-notes.md) to distinguish an exact signed kernel vector from the difference of two binary words. This propagation is a finite positive-versus-signed obstruction; it gives no bound on actual prime-gap heights.

Independent exact check: propagate the signed difference in sparse maps and enforce all affected binary exact-one rows. For m=4,8,12,16,20,24, unit propagation alone produces a contradiction (no branching). At m=8 the short named seam witness uses rows (0,0), (1,2), (1,0), (2,0), (3,8), (3,0), (4,0).
