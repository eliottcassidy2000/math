# Common nonunit pins still give a polynomial pinned-star algorithm

This extends [Cauchy's one-unit one-layer star algorithm](./cauchy-pinned-star-unit-pins-one-layer-polynomial.md) and sits between [the Huffman star](https://github.com/eliottcassidy2000/abstract-structures/blob/4f6a3d448b176e2eb7c6d45440d8cd88dc694540/research/moonshine-pinned-star-huffman-exact-depth.md) and [the arbitrary-pin knapsack obstruction](./weil-pinned-tree-layer-weight-knapsack-fptas.md). The star has a free center that can take surplus after its prescribed minimum. The prime and capacity may be binary-encoded.

**Theorem.** If there are only K distinct positive pinned leaf masses, for fixed K, the one-priced-layer-per-leaf problem is exactly solvable in polynomial input bit length. The common pin can be huge; the scored layer and nonnegative rational weight can vary arbitrarily from leaf to leaf. The same running-time regime handles many priced layers when leaves come in a fixed number of classes, each with one pinned mass and an arbitrary common layer-price profile multiplied by leaf-specific weights. It does not cover arbitrary scores across an unbounded number of pin types.

## The carry register is a count of unfinished prefixes

For a pin b and required divisibility p^j the exact minimum increment is
```
c_b(j) = (−b mod p^j), chosen in [0,p^j).
```
Thus the costs for one pin, as j varies, are precisely truncations of the *same* negative-pin digit stream. Let F be the capacity left after all pins, including the center's minimum. Discard options whose required mass exceeds the total capacity. In particular no positive leaf can clear a layer with p^j above the full capacity, so only the given capacity's bit length matters.

For one priced layer, group leaves by pin type g and layer j. Among a group, k selections should use the k largest weights. Guess the total selected count T_g for each type. Scan digit positions i in increasing order. Maintain counts N_g already selected at layers less than i, the addition carry c, and a subtraction borrow b0. At position i choose k_g from the groups with layer exactly i, with N_g+k_g≤T_g. A selected leaf contributes digit i of its negative-pin stream precisely if its target layer is greater than i. Hence the incoming sum is
```
z = c + Σ_g digit_i(−pin_g)·(T_g−N_g−k_g).
```
Emit z mod p, set the next carry to floor(z/p), and update the borrow in F minus the emitted cost; add the reward of the chosen group prefixes. Advance N_g by k_g. Start with zero counts, carry and borrow; flush the empty high positions, and accept matching T_g with final zero carry and borrow. Retain the best exact reward per state and reconstruct the chosen leaves. A carry is at most the total number of leaves by induction, since the digit sum at most n(p−1) plus carry stays below p(n+1). For fixed K the guesses, count states and transitions are polynomial, and there is no loop through all p digits.

## Multiple layers with a fixed number of ordered price classes

For a class g, write G_g(j) for the cumulative saved price upon reaching depth j; the benefit of leaf a in that class is w_a G_g(j). This allows an arbitrary, nonconvex common profile G_g. For any fixed multiset of depths, an exchange puts the smallest weights at the shallowest depths: increments depend only on the common pin, so swapping depths changes cost by zero, and sorting improves or preserves reward. At each layer i therefore assign any number of the still-unassigned smallest weights to layer i. Treat every leaf as selected and set T_g to the full class size, so no guessing is needed. Its contribution to digit i is still exactly the number left unassigned after that stage times the common negative-pin digit. The same carry and borrow recurrence applies with the newly assigned leaves' benefits at i. The argument also works for class rewards with the same increasing-differences ordering, not just multiples.

If the least increment for a requested depth clears a still higher depth, reconstruction may only improve its true reward. There is no discrepancy in the optimum: any original allocation of a leaf's achieved depth uses at least the increment for that depth, so every original optimum is represented in the digit program.

For a single nonunit pin this gives a direct distinction from the arbitrary-pin reduction: arbitrary clearing costs can be written into many different pins, but with one pin the remaining costs can only be prefixes of one stream. A finite type count is the information that has to cross the digit seam.

Exact independent checks compared the two-pin one-layer recurrence against all subsets on 360 small instances, and the ordered multi-layer recurrence against all individual depth choices on 240 instances, over primes 2,3 and 5.
