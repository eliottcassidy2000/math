# Variable macro lengths can erase order in any fixed finite endpoint bank

In the [unequal-length three-choice macros](https://github.com/eliottcassidy2000/math/blob/05a092e77c645b19b5119076e127cc750797f2b4/research/collatz-ternary-break-counter-common-modulus-unequal-macros.md), the core maps are F_i(x)=F(x)+i delta for i=0,1,2, F affine of slope lambda=243/2048 and delta=s*1140/2048. Let each macro be a chosen core followed by neutral F cores. There is a precise division between an [elapsed-centroid read](https://github.com/eliottcassidy2000/math/blob/68433217843300199338f1d6d2db2785abc56552/research/collatz-slope-one-variable-clock-centroid-without-duration.md) with bounded padding and an ordinal-order read required to work over **arbitrarily** padded macros.

## Exact price of an adjacent swap

A completed macro of length ell*k with symbol i has map
```
M_(k,i)(x) = F^(ell*k)(x) + i delta lambda^(ell*k−1).
```
Keep the two length slots k,l unchanged and swap two distinct symbols i,j. The difference between the two outcomes, up to sign, is exactly
```
(i−j) delta lambda^(ell*l−1) (lambda^(ell*k)−1).
```
This follows by expanding the two compositions; the common neutral baseline and seed disappear. It remains the same valuation after any common suffix of unit slope. In particular for an odd prime p not dividing 6 with p|lambda^ell−1 the valuation is
```
v_p((i−j)delta) + v_p(lambda^ell−1) + v_p(k),
```
by the binomial lifting identity for units congruent to one. Thus the first macro's unreported padding, not the second's duration, controls precisely how deep the order mark is.

For the particular Q=(2048^ell−243^ell)/1805 with gcd(ell,95)=1, both delta and 1805 are units modulo Q, and lambda^ell−1=−1805 Q/2048^ell. Since i−j is ±1 or ±2, the two swapped outcomes agree modulo Q^d **iff Q^(d−1) divides k**. This works for composite Q as well. Consequently Q² detects every such adjacent swap if the first macro's length in units of ell is between 1 and Q−1, regardless of the second macro length. With unbounded padding every prescribed depth can be hidden. In contrast, an exact endpoint (with the same exact initial x in the affine comparison) distinguishes the two compositions.

## No fixed finite bank recovers ordinal order when lengths are unbounded

Take any finite collection of moduli, and let M be their least common multiple. Split M into its prime-to-six part, its 3-power part and its 2-power part.

- On the prime-to-six part F is an affine permutation. Choose a positive macro length L divisible by ell and by the order of this permutation. Any full macro of length L is a translation: its neutral part F^L is identity, and its chosen offset is i delta lambda^(L−1). The translations commute. In particular the symbol lists 0,1,2 and 0,2,1 give the same end from any common input, although they swap the last two symbols. The macro lengths can even be exactly the same between the paths.
- On the 3-power part lambda has positive 3-adic valuation. Increase L by a multiple of the same period until the last L−1 neutral cores kill both the incoming input and the choice difference at the requested 3-adic precision. Both endpoints then equal the same neutral fixed-point residue.
- On the dyadic part increase L so that the common initial neutral macro specifies enough initial parity bits to give the same starting dyadic receipt. Prescribe enough extra halvings **after** the read boundary to make the measured final state zero in the requested dyadic register. These are future parity constraints, not extra cores before the read. The parity-cylinder bijection enforces them on both histories; CRT independently fixes the same odd part of the starting receipt. The positive seeds can be arbitrarily large.

Thus the two finite genuine histories have the same supplied starting modular receipts and the same final modular receipts at every modulus in the bank. They have different ordinal histories, the same total break count, and the same total duration. This is an obstruction for a **preselected finite endpoint bank** (not for a separately supplied exact starting integer, an interior read, or a bank scaled after learning a duration bound). A common preparation can also be inserted before the starting receipt if finite noncontraction throughout the path is desired.

Archive transfers: the [multiclock prime-layer cuts](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) motivate taking one period across the actual register family rather than independent return clocks; [robust tournament reads](https://github.com/eliottcassidy2000/math/commit/9654fd82e2cd7ccfd5dd7f7b355672e414e33a9e) suggest using one transposition as the smallest distinct alternative; the [Fermat/Bott integral clock](https://github.com/eliottcassidy2000/math/commit/8ee13e71f68aed5d2cf78c50dd4e42897061bfed) supplies the distinction between returning modulo a finite order and returning in the marked integer frame.
