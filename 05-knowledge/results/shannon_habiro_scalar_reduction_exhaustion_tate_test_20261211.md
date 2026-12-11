# A derived scalar fibre combines the two Habiro Tate tests

This is a formal reduction for the genuine analytic calculation, **not** a verification of that calculation. Combine [Fermat's diagonal denominator](https://github.com/eliottcassidy2000/math/commit/fe9492867c25006420540e51854dc70d7aa31c45) with the countable exhaustion test. The resulting test does not require proving that a nonunit denominator acts injectively or that the unreduced restriction maps have dense images.

Let C be the weight-one scalar section spectrum of the finite Artin cover, with the deck weight projected by its idempotent. Write H=pi_-1(C). Assume that pi_-1 of the base scalar section spectrum is zero. If a scalar a belongs to the weight-one pairing ideal I_1, Fermat's pairing factorization gives aH=0; if all that is known is a^k in I_1, use a^kH=0 instead. The contraction must be for genuine global sections, or be lifted coherently as global comparison data; separate level-by-level lifts are not enough.

**Scalar-reduction criterion.** Suppose C=lim C_n is realized by a compatible countable exhaustion. Form the *derived* cofiber D_n=cofib(a:C_n->C_n) in the marked weight. If lim pi_-1(D_n)=0 and lim^1 pi_0(D_n)=0, then H=0. In particular it suffices that pi_-1(D_n) is pro-zero and pi_0(D_n) is Mittag-Leffler, for example finite-dimensional at each fixed chart over the same coefficient field with linear restrictions. Neither condition is required on the unreduced tower. The conclusion also holds with a^k as annihilator; the reduction still uses a.

The cofiber commutes with the inverse limit because in a stable category it is the suspension of a fiber, and limits preserve fibers. The Milnor exact sequence gives pi_-1(lim D_n)=0 from the two reduced tower hypotheses. The scalar cofiber sequence then makes a:H->H surjective. Since it is also nilpotent on H, H=0. In the case aH=0, one can more directly see that H injects into pi_-1(lim D_n). Conversely, if a^kH=0 but H survives, at least one of the two reduced limit groups must survive. This is a concrete alternative target for the analytic stage: verify the global pairing scalar and compute just one derived scalar reduction on the exhaustion.

## What must be computed locally

The local long exact sequence is
~~~
0 -> pi_-1(C_n)/a -> pi_-1(D_n) -> pi_-2(C_n)[a] -> 0.
~~~
So ordinary coefficient reduction does not by itself suffice: one must check the scalar-Tor group from one degree lower. For example local a-divisibility in degree -1 together with local a-injectivity in degree -2 does imply pi_-1(D_n)=0. If the reduced tower is only available on a cofinal subchart, the same criterion applies there.

There is a related completion variant for an ordinary tower M_n: if every M_n is a-adically complete separated, a is injective on each M_n, and the tower M_n/a M_n is Mittag-Leffler, then lim^1 M_n=0. Indeed, write lim^1 as the cokernel of 1-shift on the product. Solve the difference equation modulo a by Mittag-Leffler. Lift arbitrary representatives, divide the residual by a uniquely, and repeat. Completeness sums the resulting a-adic correction in every fixed chart. This only needs one finite precision, not a separate check at all powers. It eliminates the Milnor contribution if applicable in the scalar tower.

## Why the pairing information matters

Over k[t], let every M_n=k[t] and every restriction multiply by t. Put a=t-1. This is a regular scalar on each individual M_n, and the quotient tower modulo a is the constant identity system k. Nevertheless lim^1 M_n is k[[t]]/k[t]. Indeed the map (x_n) -> sum t^n x_n induces this isomorphism: it is onto, and 1-shift maps to polynomials by telescoping; conversely a polynomial sum permits polynomial tails after division by each t^n. The class of 1/(1-t) is a nonzero a-torsion class. Thus mere reduced Mittag-Leffler and chartwise non-zero-divisibility do not imply global non-zero-divisibility or vanishing. Here a is surjective on the quotient but no power of a annihilates the whole obstruction, exactly what the genuine pairing test would have to supply.

For the Habiro Artin cover the scalar pairing, derived reduction, and comparison of the analytic exhaustion with C remain to be established. This does not construct an absolute shtuka.
