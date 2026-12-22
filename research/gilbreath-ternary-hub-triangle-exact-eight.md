# A triangle behind the ternary hub forces eight labels

In the [ternary-hub erasure schedule](https://github.com/eliottcassidy2000/math/blob/7a63b8c2cac754831881c65ba2dbc63c7e708a61/research/hadamard-gilbreath-ternary-hub-erasure-bipartite-test.md), suppose the binary pair schedule graph G is 4-colorable and contains a triangle. The exact checksum alphabet is **eight**, not seven. With uniform words in this fixed binary/ternary sector, the optimal expected binary prefix length is exactly three bits, even if the encoder uses more symbols.

## Lower bound: a 24-word restriction

Fix one local clique-cell per window, and freeze every binary address outside three positions forming a triangle in G. Retain the ternary address. This gives 24 words (eight binary addresses, three ternary labels). Any checksum class takes at most one word at a binary address. It cannot take any words at neighboring binary addresses: their difference in one binary position and possibly in the ternary position is an allowed erasure pair.

If a class uses both parities of binary address, each pair across parities must consist of antipodes, since otherwise their distance is one. No address has more than one antipode, so the class has size at most two. If a class uses only one binary parity, every pair of distinct addresses differs in two triangle positions. These form allowed binary pairs, so the class must use a different ternary label at each address and has at most three words. Thus each class on the 24-word restriction has size at most three and at least eight labels are necessary.

## Upper bound for every 4-colorable G

Assign each binary position i its graph color b_i in F_2^2. Embed the three ternary labels injectively into F_2^2 by a map f. The checksum is
```
(sum_i x_i mod 2, f(T) XOR xor_{i:x_i=1} b_i).
```
Any change of one binary bit flips the parity, even if the ternary label also changes. A ternary-only change is read by f. Flipping an eligible binary pair changes the second component by b_i XOR b_j, which is nonzero. There are eight possible outputs. The local balanced bit/trit colorings of the archived witness lift the check from this mixed-Hamming quotient to each full window.

## Uniform mean, including codes with extra labels

For each fixed outside address the restriction above bounds the maximum class mass by 1/8 under uniform binary and ternary addresses. This also holds when conditioning on local clique-cells in the actual witness; averaging over cells preserves the bound. Entropy is at least three, and a three-bit fixed code attains it. So, on the class of 4-colorable schedules containing a triangle, the triangle is an exact obstruction and the packet needs no extra prefix framing in a fixed sector. This does not settle triangle-free nonbipartite schedules or assert prime occurrence.
