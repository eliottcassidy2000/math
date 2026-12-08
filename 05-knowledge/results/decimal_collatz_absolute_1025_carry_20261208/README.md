# The 1024 Collatz identity as an exact 1025 tournament return

This continues the [three independent tournament clocks](../pythagorean_closure_three_prime_switches_20261208/README.md). The provenance matters: the [decimal radix and norm atlas](../decimal_1024_extensions_20261116/EXACT.md) already classified the synchronized radix identities, and its [coupled sum–product extension](https://github.com/eliottcassidy2000/math/commit/0781cd7dd8a0cb671051249695926d6399cede85) already gave the factorization 1025=25·41. The new work is to compare its two absolute tournament realizations under another read, and to test whether the summands of 1024 can be preserved individually.

## The earlier Collatz and Pollock readings

Encode the *unaccelerated* odd arrow n→3n+1 by n→2^n. At n=3 the lift is 8→1024 on encoded labels, with 1024=10³+3·8. It is not an ordinary Collatz step from the integer 8. The inherited classification gives only n=1 and 3 at synchronized base ten, producing 16=10+6 and 1024=1000+24. Dividing the latter by 8 gives 2·4³−5³=3. The integer norm F(x,y,z)=x³+2y³+4z³−6xyz has an exact unit orbit connecting (1,1,0) to (−5,4,0); the old work distinguishes all the modular returns from the rare literal zero in the third coordinate. Specifically, on its potentially returning branch the excluded cases t≥2 have valuation 3+v₃(t(t−1)) for that coordinate. Thus matching zero modulo 3^r leaves two narrow cylinders, near 0 and 1, even though neither gives a new exact zero. Compare the current tournament tail: the normalized carry has v₃(F(j)−F(k))=v₃(j−k) after stripping its initial factor 27. In both cases, digit control alone is not exact closure.

The same normalized identity says (4,4,−5) and (1,1,1) have equal sums and equal sums of cubes. Their quadratic moments differ by 54, so translating both by t gives a difference 27t in signed tetrahedral sums; that is the older [Pollock mirror move](https://github.com/eliottcassidy2000/math/commit/fd19c608c597ccddd4aa51786f5af5a8a87ee5fc). The [Latin fringe](https://github.com/eliottcassidy2000/math/commit/341cefbc8f8c2786d7bc8eb50c6bad91227de537) preserves yet another reading, making the 1000+24 split a literal cell count. Neither attachment law transfers verbatim to tournaments.

## A genuinely physical equal-height exchange

Let H,Q be the ordinary and ordered two-cover counts (including empty slots). The two-terminal wrap of T counts H+Q, by splitting paths according to whether they use the new backward seam. It also has two-cover count 4Q−2H+2P₃: before reversal the two outer vertices have two independent slot choices; the forward seam paths remove 2H; reversed-seam paths distinguish the slot of the two endpoints, two pieces of T on either side, and a third slot, adding 2P₃.

- **Binary branch.** Wrap a transitive ten-vertex core (H,Q,P₃)=(1,2¹⁰,3¹⁰). The result is a strong twelve-vertex tournament with (H,Q)=(1025,122192).
- **Factored branch.** Join two four-vertex H=5 cores (mask 8) and one six-vertex H=41 core (mask 3136), with the same bit conventions as the previous clock notes. Their Q readings are 32,32,416. Both readings multiply under joins. The result has (H,Q)=(1025,425984), on fourteen vertices.

So H returns exactly while Q changes, by 303792. This is a switch between architectures, not a one-arc flip on the same tournament. The two log vectors mod 19,37,27 are (13,17,15) and (2,26,5): the new switch changes the relative phases by (−20,−19) modulo 18. It gives a real additional response channel while preserving the exact current count 1025. Its two-column determinant with the 73-switch is 237 (index three mod18), and with the 77-switch (taking the 1025 direction as first column) it is 290 (index two). It does not replace either unrestricted direction by itself. More fundamentally, repeated *ordered joins* with this bank multiply the ordinary count by 1025, so that operation is not a way to return to 1025 indefinitely.

## The literal 25+1000 split is not physical in this seam

A tempting implementation of 1+1024=25+1000 is to wrap a tournament having (H,Q)=(25,1000). Such a tournament does not exist. Here is a sharp proof for this interface, not an absence statement about 1025.

Use the odd-cycle packing expansion of Rédei–Berge (see [Grinberg and Stanley](https://arxiv.org/abs/2307.05569)). At order n an odd-cycle packing with c cycles covering ℓ vertices contributes 2^c to H and 2^(n−ℓ+2c) to Q. This gives Q≥2^n, Q≡(−1)^n H mod3, and Q≤2^n+(H−1)2^(n−2) (each nonempty packing uses lengths at least three). Thus a candidate must have even order ≤8, and orders ≤6 give Q≤448.

At order 8, let c₃,c₅,c₇ count the indicated cycles, and d₃₃,d₃₅ count disjoint cycle pairs. The two readings give

    c₃+c₅+c₇+2d₃₃+2d₃₅ = 12,
    16c₃+4c₅+c₇+8d₃₃+2d₃₅ = 93.

Their difference gives 5c₃+c₅+2d₃₃=27, so c₃≤5. Also Q≡8 mod16 forces c₇ odd. A strong order-eight tournament has at least six directed triangles: start with a directed triangle and grow a strong induced set S. A vertex with mixed contacts to S contributes a new triangle (use a directed path in S from its out-neighbours to its in-neighbours). If none has mixed contacts, whole-tournament strongness forces a reversed edge from a vertex dominated by S to one dominating S; these two enlarge S and contribute |S| new triangles. Thus at least one triangle is gained per vertex, as claimed.

The candidate is not strong, and its seven-cycle forces a strong seven-vertex component and one singleton. That component would have (H,Q)=(25,500). The replay checks all 2¹⁵ tapes with a fixed directed Hamiltonian path on seven vertices (every tournament admits such a labeling). Among H=25 its only Q values are 548 and 608, so 500 is absent.

**Consequence.** In the 105-cell fringe analogy the 1000 and 24 are physically meaningful separate regions. In this tournament seam the exact sum is also physical, but the arithmetic decomposition does not respect the two available ports. What survives instead is the change from the add-one-to-1024 seam to the 25×41 ordered join. The useful next target is an equal-height exchange with a marked continuation that can be repeated without multiplying H or growing the absolute error, not a rule requiring every arithmetic splitting to be physically legal.
