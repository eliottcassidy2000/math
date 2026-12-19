# One priced radix layer per spoke is tractable on a unit-pinned star

This separates two assumptions in [the pinned-star Huffman dictionary](https://github.com/eliottcassidy2000/math/blob/4f6a3d448b176e2eb7c6d45440d8cd88dc694540/research/moonshine-pinned-star-huffman-exact-depth.md) and [the layer-weight knapsack boundary](https://github.com/eliottcassidy2000/math/blob/d8c2460f9926281d8194b60ce3627279916d0b7d/research/weil-pinned-tree-layer-weight-knapsack-fptas.md).

**Theorem.** Each leaf requires one unit. At leaf i there is just one priced layer j_i>=1, of arbitrary nonnegative binary-encoded rational weight w_i, paid if its mass is not divisible by p^(j_i). The center may have any fixed pinned minimum, and takes any surplus. This exact minimum loss and an optimal placement are computable in polynomial input bit length, with no iteration up to p or the total capacity. Layers may differ across leaves. It does not cover many separately priced layers on each leaf.

Let F be free mass after pins. Clearing leaf i requires at least p^(j_i)-1 free units and that much suffices. Thus maximize the sum of saved weights with those costs. For a proposed number t of cleared leaves, the budget is equivalently

    sum_{i cleared} p^(j_i) <= F+t.

Group leaves by j. Within each group, clearing k leaves should pick the k largest weights. Let W_j(k) be the corresponding prefix sum. Process radix positions from least significant to most significant. State: number n used so far, carry c in summing the chosen radix powers, and borrow b in subtracting this sum from F+t. At position j choose k<=size(group j), subject to n+k<=t. Payoff increases by W_j(k); use output digit r=(c+k) mod p, next carry floor((c+k)/p), and next borrow 1 iff r+b exceeds digit j of F+t. Keep maximum benefit for each state. Process enough extra empty positions to finish both arithmetic operations and accept with n=t, carry and borrow zero. Maximize over t. Reconstruct by assigning chosen leaves p^(j_i), all others one, and giving remaining mass to the center.

Carry is bounded by the total number of leaves, never by p. The number of positions is polynomial in the encoded capacity (discard any clearing option whose required mass already exceeds the total) and in the maximum allowed layer. The number of guesses, states, and transitions is polynomial in the number of leaves and bit length. Comparisons of rational weight sums are exact. If a layer zero is allowed, its price is never paid and can simply be deleted.

The hardness construction with arbitrary pins uses leaf demand p^j-c_i to get arbitrary clearing costs c_i. With one pinned unit the common subtraction by one can be removed by retaining the cardinality t, leaving a tractable carry state. This is not the classical Huffman objective, which prices every charged layer of a spoke equally; both special cases cease to have the unrestricted price model.

Independent exact replay: 1,120 seeded small instances over p=2,3,5,11 and layers through 4, comparing against every cleared subset. All exact optima agreed.
