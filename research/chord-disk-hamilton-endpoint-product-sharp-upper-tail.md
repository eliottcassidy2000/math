# The limiting chord-disk spectrum has a sharp upper-end tail

In the [two-endpoint product law](https://github.com/eliottcassidy2000/math/blob/2c227613f133f04efac50f2e4a1fdc24237d60fe/research/chord-disk-hamilton-endpoint-product-law.md), the limiting normalized Hamilton count is XY for independent copies of the Doob-walk register X in [4/3,2]. At the upper endpoint the exact asymptotics are

    Pr(2−X <= δ) ~ (δ/2) log₂(1/δ),
    Pr(4−XY <= ε) ~ (ε²/32) log₂²(1/ε).

This is a statement about the limiting law, i.e. take the radius to infinity before shrinking the window. It is not a uniform finite-radius estimate or a Chan–Pak coverage theorem.

## Read the highest cylinders

Use the binary normalization X/2, so every d-bit cylinder has width 2^(−d). A valid cylinder with final walk height h has exact probability (h+1)2^(−d), by telescoping the Doob weights. Put n=floor(log₂(1/δ)), and take d=n+k with k=floor(sqrt(n)). Every cylinder meeting [1−δ/2,1] has its first n−1 bits equal to one, since this interval lies in the highest such cylinder. Every completion of its remaining k+1 bits is allowable for sufficiently large n; its height h lies between n−k−2 and n+k. Thus every full cylinder in the window has probability (n+O(k+1)) times its width. Sandwich the window between its full cylinders and all intersecting cylinders; the loss or gain in width is at most 2·2^(−d)=o(δ). This proves the first equivalent, with no assumption on the subsequent bits.

## Combine the endpoints without losing the joint constant

Let U=2−X and V=2−Y. For t descending to zero, the finite positive measure on [0,1] given by the distribution of U/t restricted to U≤t and divided by Pr(U≤t) converges to uniform measure: the preceding equivalent gives Pr(U≤ut)/Pr(U≤t)→u at every u in [0,1]. Independence gives the product uniform measure for the two scaled variables. The triangle u+v≤1 has area 1/2 and its boundary has zero area, so

    Pr(U+V <= t) ~ (1/2) Pr(U<=t)^2
                ~ (t²/8) log₂²(1/t).

Finally 4−XY=2(U+V)−UV. The event U+V≤ε/2 implies the product bound. In the other direction write 4−XY=2U+XV with X≥4/3; if this is ≤ε then each deficit is O(ε). Consequently UV=O(ε²) and U+V≤ε/2+O(ε²). The two sum bounds have the same leading constant, proving the result.

Near the upper edge it is therefore the *simultaneous* high endpoint behavior that controls the count: multiplying a one-sided concentration bound by itself without accounting for the triangle in the two marked deficits would miss the factor 1/2.
