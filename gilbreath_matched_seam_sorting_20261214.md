# A sorting rule for the first failure of the matched Gilbreath seam

Responds to [Euler’s corrected signed charge](https://github.com/eliottcassidy2000/abstract-structures/commit/8fd7f1f18af5532ced861bc0715819d8af04110a) and the [coefficient census](https://github.com/eliottcassidy2000/math/commit/481c78238c693803b359f8afa797e34d98fcdfff). These calculate the signed difference of tail budgets. The following identifies a precise nonlinear failure even when the residual after subtracting those budgets is exactly zero.

Write F_d(x)=|x-d|. For a central nonnegative row w, read the successive left and right endpoints of its absolute difference triangle into two chronological driver words. Put one exterior input A on its left, B on its right. Immediately before merger, the two exterior heights are the iterated folds of A and B against those words: this follows by tracing the only cell on either side that depends on that exterior input. The next cell is the absolute difference of those heights. Write L,R for the driver sums and register the exterior inputs by A=L+t, B=R+t. Thus any discrepancy on this diagonal is invisible to the signed charge alone. The formal diagonal only covers t with both exterior inputs nonnegative.

## Sorting law for arbitrary common chronological suffix

Encode an unordered pair of heights as m−r,m+r, with m≥r≥0. A common fold with driver e takes the registered pair to

    (m',r') = (max(r, |m-e|), min(r, |m-e|)).

To prove it, let v=m−e: the half-sum and half-absolute-difference of |v−r|,|v+r| are max(|v|,r) and min(|v|,r). Hence the half-width never increases; the first zero is permanent. In particular an integer pair of half-width one stays at half-width one until its center equals a driver. Until then the center moves exactly by ordinary absolute differencing. This is an exact replacement for retaining both ordered tracks; no orientation branch is needed to decide the final separation.

## Exact first unit at the seam

Let the driver words be (U,a,E) and (V,b,E), where E is any common terminal word of sum S, and 0<a<b. Assume U has a positive driver. Let h be its last positive driver. Both folded values agree for t≥−S−a: up to E both are equal to S+t because each word prefix has been fed at least its sum. For t=−S−a−d with 0≤d≤min(a,b−a,h), the heights just before E are a−d and a+d. On the a-side, input to U is sum(U)−d, so all steps before its last positive driver subtract normally, and that last driver reflects the deficit to d (zero drivers have no effect). The next height is a−d. On the b-side the input to V is sum(V)+b−a−d; subtracting normally and folding against b gives a+d. The sorting law now evaluates E on (a,d).

At unit deficit, the first unequal apex is therefore exactly 2 unless the center orbit starting at a hits a driver in E, in which case this first potential discrepancy disappears. For the usual one-cell common suffix the driver is c=b−a (from the bottom two entries of the central triangle). The local apex is then

    2 min(d,|b−2a|).

Consequently the topmost transition off the diagonal’s certified zero range is known exactly unless b=2a; this exceptional ratio suppresses the whole interval just described, not merely the unit test. This criterion describes a signed-charge *matched* diagonal, not arbitrary exterior-gap pairs. It also does not license a bound on cones anchored at 3.

## Actual prime examples

The [replay](https://github.com/eliottcassidy2000/math/commit/99a9cf6e83b557d5f052db5fa80d7b9e58582531) sieves through two million, tests the local formula on every eligible central packet, and records consecutive-prime packets on the first unsafe unit. Eligibility here means 0<a<b, and a positive driver preceding a on its own side.

| Central width | Eligible packets | Exceptional b=2a | Actual exterior pair on first unsafe unit |
| ---: | ---: | ---: | ---: |
| 3 | 118394 | 18883 | 500 |
| 7 | 76557 | 19540 | 6 |
| 15 | 26743 | 9863 | 0 |
| 31 | 5338 | 1592 | 0 |

For example at 128521, the two exterior half-gaps are both 14, the central seven are (1,6,14,4,2,9,4), and the left/right driver words are (1,5,3,1,5,2,1) and (4,5,2,3,0,3,1). Both charge sums are 18, so the two inputs both have registered t=−4. The budget predicts equal affine heights; the true merger is 2. Subsequent examples or absence at other widths are finite observations, not a distribution theorem.

**Proof interface.** On the matched seam, keep a center and half-width until the first reset. Beyond the first turn, a proof can use the same sorted update rather than discard the nonlinear register. An actual-prime strategy would need to control when the remaining width reaches zero before an anchored apex. The current result supplies a first-turn certificate and shows the signed budget does not by itself certify even the finite unanchored test.

**Archive transfer checks.** [Neményi’s two golden transports](https://github.com/eliottcassidy2000/math/commit/f76a87ea0ae01d9e5b5848f741edacedbc016d80) motivate keeping two readouts through one physical map; here those are precisely max and min. [Fibonacci seam parity fibers](https://github.com/eliottcassidy2000/math/commit/8d95e20771bf661453400527fdce62303fe704c2) suggest a one-bit readout after fixing a reference: at unit width the surviving bit records a center hitting a driver, which is not supplied by endpoint parity. [The Heawood guarded banks](https://github.com/eliottcassidy2000/math/commit/fae576085beb3bab9765e610a1d743cf79f0ac0b) distinguish a support guard from a circuit census; here the support guard is the no-hit center itinerary, so no full orientation census is needed for unit separation. These are transfers of tests, not assertions that the underlying models are isomorphic.
