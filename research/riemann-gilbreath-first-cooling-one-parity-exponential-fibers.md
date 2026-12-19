# Exponential one-parity first-cooling fibers with every site hot

Let the first-cooling read of an old front at positive input half-gap h be the first site with old height at least 2 and outgoing |u−x| at most 1. [One-parity tomography with a known old parity row](https://github.com/eliottcassidy2000/math/blob/f9b6d97c34c6ba2027c9233e1ec2628fb0086367/research/gilbreath-first-cooling-right-edge-tomography.md) recovers every old front. The old parity row is not a cosmetic side input: without it there are exponential fibers, even on the alphabet {2,3}.

**Construction.** Start with a fixed prefix 2 for odd queries, or 3 for even queries. Repeat either U=(2,3,3) or V=(3,2,3), independently k times. For either choice, include a common final 2 if desired (already the last site is fixed). Each of the 2^k positive fronts has the same all-hot mask, histogram, maximum 3, and apex 3 without the optional tail.

After the fixed prefix a surviving input is odd and at least 3. For such an input u compare the first two sites of U,V:
- At u=3 they both stop at the first site.
- At u≥5 both survive the first site and arrive after the second with |u−5| (equal because their shared total is 5). If that is 0, both stop there.
- Otherwise the common output is even and at least 2. Both next sites are 3; if this does not stop the query, their common output is odd and at least 3.

Thus every block acts identically on the input domain it physically sees, returns to that domain unless it stops, and reports the identical internal first hit. The full one-parity response agrees across all 2^k fronts. The example needs only length 3k+1. Any auxiliary summary that works with that response carries at least k extra bits on this fiber. The missing bits are exact: the k parities at the first cells of the blocks determine the front within this family.

To see why the opposite query parity suffices to break the alias, apply the [right-edge formula](https://github.com/eliottcassidy2000/math/blob/1da0de113e9b5b523fd2e28127db524c7123402b/research/riemann-gilbreath-first-cooling-observability-two-appends.md) to the first differing cell. Its two prefix sums differ by 1, so the two consecutive right edges become distinct after rounding to one of the two parities, and equal after rounding to the queried parity. The information resides in the other half-gap phase, not in aggregate mass or a lack of hot sites.

This is a synthetic controllable-query obstruction, not an asserted prime window. It uses the atlas's distinction between an observation and an anchor: the same full observation on one allowed query domain can lose a separate addressed bit per block, even when every site itself is eligible. Compare the [first-hit and short-ledger cards](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md#discrete-geometry-and-dynamics).
