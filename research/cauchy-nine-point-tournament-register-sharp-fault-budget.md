# Sharp fault budget for the nine-point tournament register

This extends the [three-layer difference register](https://github.com/eliottcassidy2000/math/blob/ec15fefb23a65dcc0b658cc69a2fc721f5836cbe/research/cauchy-elliptic-point-groups-tournament-bank-modular-tensor.md) for either C9 or C3². Compare the [inverse-twist cost example](https://github.com/eliottcassidy2000/math/blob/7591ed643533b72c28e1a9b1748831548564c9b4/research/erdos-elliptic-inverse-leg-twists-first-ordinary-rung.md): a scalar cost can report a nonzero twist without recording its sign. The present fixed bank identifies the signed *difference label*, tolerating independently corrupted or missing tournament readings. This is not a bound for adaptive or general tensor-wire protocols.

For e erased layer answers and f adversarial wrong layer answers, let d=e+2f+1. The sharp minimum bank length (allowing repeated or converse layers) is
```
t = 2d     if d is even,
t = 2d+1   if d is odd.
```
The same optimum is attained with distinct oriented layers for d≤8. For d>8 no distinct bank can suffice; there are only sixteen Cayley orientations. If converses are also forbidden as duplicate queries, the same optimum is attained for d≤4 and nothing higher is possible.

Proof: the four inverse pairs of nonzero differences give four complementary pairs of words, and every such assignment is independently realizable by half-set tournament layers. The exact error-and-erasure criterion is minimum Hamming distance at least d: if two answers differ in at most e+2f places, erasing up to e of the differing places permits the remaining differences to be split into at most f lies from each; the converse follows by the triangle inequality on the nonerased coordinates.

Write the four chosen representatives as ±1 rows of length t. Between two non-opposite representatives, both a distance and its complement must be ≥d; hence t≥2d. At equality the four rows must be orthogonal. Normalize the first to all +1 by column sign changes. Each of the next two rows is balanced, and orthogonality forces their sets of +1 positions to intersect in t/4. Thus t is divisible by four, ruling out equality for odd d. For even d write t=4k and concatenate k copies of a normalized 4×4 Hadamard matrix. Representatives are orthogonal, so every non-opposite distance is 2k. For odd d, use t+1=4k in the same construction and delete one column: distinct representatives then have inner product ±1, and the minimum is 2k−1=d.

For the distinct-layer claim, classify a normalized sign column by its final three signs. The four columns with an even number of minus signs form one orthogonal block (the rows are orthogonal), and the four odd columns form another. Each normalized column corresponds to two distinct actual layers, one its converse. This gives four disjoint oriented blocks using both parities and their negatives, or two disjoint blocks up to global reversal. The lower bound rules out any larger d under the respective counting caps.

Concrete costs for the pair of equal-trace elliptic reductions: a clean bank needs three layers; one erasure needs four; one wrong reading needs seven; one wrong plus one erased needs eight. The bank and its cost are identical for both groups, but composing the decoded translations distinguishes the towers. The signed group comparison is therefore strictly richer than the exact optimal fault budget.
