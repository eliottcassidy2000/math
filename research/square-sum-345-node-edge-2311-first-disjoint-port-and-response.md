# The 3–4–5 square-sum components change from sites to edges

This starts from the [November component decomposition](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/session147_square_sum_20261103/inheritance/INHERITANCE.md), the [September 2,3,11 decoder](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/decoder_prime_square_20260925.md), and the [named-port archive](https://github.com/eliottcassidy2000/math/blob/8085d6ee35dc634ae06d65e1ab9d6aff50cd254b/05-knowledge/results/clocks_carriers_genus_20261102/TREE_PORTS.md). The node-to-edge interpretation below gives an exact follow-up to the [Henriksson equation atlas](https://github.com/eliottcassidy2000/math/blob/08426eecccc0675f5b7a128cf0dfb4d660e821fb/research/henriksson-selberg-25-switched-cycle-trace-delay-and-number-atlas.md).

## The actual switch on the same three components

Let Q_N be the square-sum graph on [1,N]. Remove 13,14,15 at both orders. At N=15 the surviving components, marked by the respective unique odd-square escape primes 3,11,2, are
```
A: 10–6–3–1–8,       B: 12–4–5–11,       C: 2–7–9.
```
Their **site** counts are (5,4,3) and their edge counts are (4,3,2). At N=18, the new labels 16,17,18 enter solely by the 25-square edges 9–16,8–17,7–18. The **edge** counts now become (5,3,4). Thus there are 12 old sites and 12 new edges, with the smaller two Pythagorean legs exchanged. This is not an order-by-order coincidence: the three added edges are all ports of the same reflection x↦25−x. Nor can the count match be made componentwise while leaving the prime anchors fixed: the 11-component has one fewer edge than its old number of sites and the 2-component has one extra. One channel really must cross between them.

The square box 9+16=25 is therefore also a count of ordered pairs of old sites on the two smaller components versus the largest, and of ordered pairs of new edges in the corresponding exchanged components. This gives a concrete meaning to the same square numbers in the finite graph: it does not assert that the numbers forced Henriksson's choice of exponents.

## The crossing channel appears at exactly 20

Restore 13,14,15. Use the sources R={2,3,11} and terminals T={16,17,18}; a link uses three vertex-disjoint paths, each pairing one source with one terminal, with no other marked endpoint in its interior. **The first link is at Q₂₀, where the pairing is forced: 2→18, 3→17, 11→16. There are exactly four links.**

At orders 18 and 19, the set {7,9,16,18} has only the external edge 2–7. Both 16 and 18 must be reached and none of the sources lies inside, so that one-edge cut forbids even edge-disjoint links. Vertex 19 does not touch this cut. Vertex 20 enters by exactly 5–20 and 16–20, of square sums 25 and 36. Now
```
2–7–18,       3–1–8–17,       11–5–20–16
```
is a link. In any link, 2–7 and 20–16 must be the two entries into the cut, with 2 itself the first source. The path via 20–16 cannot go to 18: it would use 16, already a terminal. Thus 2→18 is forced, as is the endpoint 16 for the path via 20. Source 11 can leave via 5 or 14, but 14 in Q₂₀ leads only to 2 (another marked source); hence 11→5. It cannot then leave B toward 17 without going via 4–12–13–3 and passing the marked source 3. Thus it is forced through 5–20–16. Likewise 2–7–18 is forced. What is left for 3→17 is the theta with hubs 1 and 6: the three internally disjoint hub paths are 1–3–6, 1–15–10–6, and 1–8–17–19–6. It supplies exactly four simple 3-to-17 paths, by taking either side from each endpoint to its hub and using the middle hub path exactly when the hubs differ.

There is also a literal aliquot transport on the old seam. Since 22=2·11, its proper-divisor sum is 1+2+11=14, precisely the removed site that joins 2 and 11 once restored. After the first repair at 20, the next aliquot iterate is s(20)=22. At its own graph birth, 22 contacts exactly 3 and 14 (sums 25 and 36), so it makes a second route across the same marked chart: 3–22–14 joins the remaining escape prime to the old 2/11 seam. The two distinct ages matter: the extra link already exists at 20; the aliquot successor produces this additional seam at 22.

## Exact positive marked read

Give each edge unit conductance; keep the six sources and terminals as boundary. Write C for the nonnegative cross-conductance block (the negative off-diagonal block of the Laplacian Schur complement), with row order (2,3,11) and column order (16,17,18). At 20 its exact value is
```
       16     17     18
 2     1/5     0     2/5
 3     1/14    2/3    0
11     2/7     0      0
```
Eliminate the three disjoint sets of interiors, holding the six marked voltages fixed. In C, the interior hub 7 connects to 2,18 by unit edges and to 16 by a two-edge path. The star rule gives 1/5 and 2/5. In B, the hub 5 connects to 11 by one edge, to 3 by four, and to 16 by two; the same rule gives 2/7 and 1/14. In A, the two equal paths from 3 to 17 through hubs 1 and 6 each have length three; the symmetry interchanging the two hubs makes their connecting branch carry zero current. Thus the entry is 2/3. Other cross entries vanish because every connecting path passes another boundary. At 18 and 19 the row from 11 was identically zero. The absolute determinant at 20 is **8/105=(2/3)(2/5)(2/7)**; all three factors are realized by the forced pairing, not inferred separately from the sizes.

A second exact replay uses the all-minors matrix-tree determinant. For L_N the Laplacian, delete rows R and columns T and take the absolute determinant. At N=18,19,20,21,22 it is respectively 0,0,416,1484,3710. At 20 the interior principal determinant is 5460 and gives 416/5460=8/105 after normalization. The minors count simultaneous boundary linkages with signs; they are not the raw number of simple triples (four at 20). Thus a graph grown by the six named marks actually realizes the move from a rank-deficient read to a full-rank common response. It suggests a usable tournament/Selberg comparison requirement: keep the paired transport matrix and check its mixed determinant, rather than comparing the three site/edge counts or three separate scalar reads. This determinant is a finite graph certificate, not an automorphic GRH or an arithmetic Frobenius proof.
