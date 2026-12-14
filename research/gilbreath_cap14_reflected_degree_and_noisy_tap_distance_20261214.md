# Minimum-window degree over all offsets, and exact noisy-tap costs at every distance

The input family is the fixed cap-14 mode-2 ordered, 89-wheel-admissible relative-shape bank. The Rule 90 block is clean; its auxiliary raw observations are second bits of half-gaps. The result concerns reconstruction within a coarse block, not a claim about unbounded prime gaps or an arithmetic wall. Tap count, number of output letters, and algebraic degree are separate.

## Optimizing the block changes the degree budget

[Euler's deepest-block degree calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/82b740b46b5a6b9ed49160333790cc6dc75b9fef/cards/marked-ray-escape/gilbreath-cap14-checksum-degree-budget.md) gave 6/5/4 for the deepest 57-label block. The minimum unchanging physical width is still ten cells. But across **all** ten-cell blocks, the linear/quadratic/cubic tap costs at 57 labels become **5/4/4**. At 58 labels, across all minimum seven-cell blocks, the respective minima stay **5/4/4**.

| Labels | Depth | Zero-based offset(s) | Degree ≤1 | Degree ≤2 | Degree ≤3 |
|---|---:|---:|---:|---:|---:|
|57|42|1, 3|6|4|4|
|57|43|0, 3|6|5|5|
|57|43|1, 2|5|5|5|
|57|44|1|6|5|4|
|58|42|3, 5|6|5|5|
|58|44|3|5|4|4|

Thus the necessary cubic on four taps is real in the *fixed deepest frame* and goes away when the same-size window moves up two rows. For 57 labels the four-tap quadratic can use (0,21,54,55) at (depth 42, offset 1), with polynomial a+c+bd over F2 in that tap order, and a five-tap XOR can use (0,37,53,54,55) at (43,1). The [replay](https://github.com/eliottcassidy2000/math/blob/13622273d327090b2472dc24c8cd79fc156c66f8/research/replay_gilbreath_cap14_global_degree_and_noisy_taps_20261214.js) explicitly outputs these polynomials. Reflection sends the offset j of a block of length k in a binary row of length r to r−k−j; tap i goes to n−2−i. All shape conditions commute with reversal, which explains the paired rows and supports, not the minima in one representative.

For each block put an equation on each colliding pair, requiring its two auxiliary values to differ. A candidate degree gives the monomial columns; the all-ones vector must be in their span. The replay enumerates each minimum-width block that admits a bit, branches on an uncovered collision to list all relevant supports through size six, and uses exact binary elimination. A support that already covers the collision pairs can still gain a new monomial with an extra tap, so the enumeration retains its supersets.

## Arbitrary noise distance, with repeated observations

Now decode from the clean binary block **and** noisy raw answers; do not demand that those answers be compressed to one block-independent output letter. A repeated tap means an additional separately corruptible copy of the same second bit, not another coordinate of the integer. For any integer distance h≥1, each pair in one binary fiber needs at least h copies on coordinates where it differs. This is necessary and sufficient for tolerating s wrong answers and e known erasures if h=2s+e+1: Hamming balls are disjoint after all possible e erasures exactly under that inequality.

In the deepest reported block at each size (56: width 11, depth 43, offset 0; 57: width 10, depth 44, offset 1; 58: width 7, depth 44, offset 3), the exact number of raw observations is:

| Labels | Optimal length to ensure distance h | One wrong answer (h=3) |
|---:|---:|---:|
|56|ceil(11h/2)|17|
|57|3h|9|
|58|3h|9|

No distinct-coordinate-only bank reaches distance two in any of these three deepest blocks. At 57 the singleton difference sets {0} and {55} force h copies each, and at 58 these are {1} and {55}. After paying those, there is at least one collision that distinguishes neither paid position, costing h more. One further coordinate covers all remaining pairs: 12 at 57 and 16 at 58.

At 56 the singletons {0}, {1}, {53}, {54} cost 4h. After their deletion, three remaining edge supports have empty triple intersection, so any observation pays for at most two of them and the residual budget is at least ceil(3h/2). Exact certificates: coordinates (9,38,44) cover each residual pair at least twice, and the two-coordinate bank (9,38) covers each at least once. Repeat the three-coordinate bank floor(h/2) times and add the two-coordinate bank for odd h. The replay verifies those incidence certificates directly against the same shapes and clean windows. The lower bound uses only the local singleton and triple-support tests, not a numerical fit from h=2 and h=3.

A future wall application should use a collision edge only when the *wall-hazard value* differs, rather than requiring reconstruction of every shape. The methods above do not supply such a hazard law or an uncapped bound.
