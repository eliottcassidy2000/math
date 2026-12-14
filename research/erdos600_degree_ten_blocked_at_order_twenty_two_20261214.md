# Degree ten cannot block a cap-two insertion at order 22

This is a step on the [actual Erdős #600 graphs](https://conjectures.io/problems/erdos600-erdos-600-parts-i), not the cycle-trade model. In a cap-one insertion obstruction on at most 22 vertices, the maximum degree is at most eight. In particular a degree-ten root cannot be an obstruction one order beyond the [order-21 theorem](https://github.com/eliottcassidy2000/math/blob/c1139b556c0d187525fd9cae119ad92c084565a3/research/erdos600_same_order_gain_through_twenty_one_contact_matching_20261214.md). This specific argument alone does not settle degree eight at order 22.

Use the [exterior page graph](https://github.com/eliottcassidy2000/each-problem/blob/b2657d66f8228ff07dc6074c1e615a5370cedf3a/erdos-600/exterior-page-graph-and-degree-eight-insertion-obstruction.md). Every nonedge with common neighbors must have at least three; otherwise insert it. A root of degree d≥12 leaves at most m=9 exterior vertices, and the bound d(d−2)≤((m−2)/2) floor(m²/4) already rules it out. All degrees are even, so consider d=10 and pad the graph by isolates to order 22. The ten link vertices occur in five matched pairs and there are eleven exterior vertices.

Each link endpoint sees an even number of exterior contacts because its contacts are paired by its pages. It sees at least four, since each of the eight endpoints across the other link pairs must appear in at least two cross-pair witnesses, whereas one exterior contact supplies at most four. Opposite link ends have disjoint exterior neighborhoods. Thus each coordinate has endpoint counts (4,4) or (4,6) in some orientation; the eleven exterior places cannot support (4,8) or (6,6). Call counts 4 low and 6 high. Every contact of a low end is full (uses all five link pairs) and pairs any other specified cross contact exactly twice, by equality in the preceding count. Nonfull exposures have 0,3 or 4 contacts and use only high ends.

## A bound for the full words
Write F for the full word count and E for the number of full–full page edges. Full words are binary on the five link pairs. For a page edge they differ in four coordinates, and the common coordinate determines its page, at most once per vertex. Two vertices with identical words cannot share a full page neighbor (it would use the same marked coordinate twice). For two different words, a common full neighbor corresponds to two moves of weight four; their xor must be a two-coordinate mask and then there are only two orders for the moves. At each move there is at most one actual neighbor, even when word labels have multiplicity. Since the page graph is triangle-free, its full-induced graph therefore satisfies
```
Σ_x binom(deg_full(x),2) ≤ 2[binom(F,2)−E].
```
As in the [order-21 two-path argument](https://github.com/eliottcassidy2000/math/blob/c1139b556c0d187525fd9cae119ad92c084565a3/research/erdos600_same_order_gain_through_twenty_one_contact_matching_20261214.md), this counts actual marked landings, not distinct words. In particular F=8,E≥15 is impossible (Cauchy gives left side at least 2E²/8−E≥41.25, right side at most 26); F=10,E=25 is likewise impossible.

## The contact moments close the remaining cases
Let e be the number of high ends. If e≤4 a coordinate with two low ends forces F=8. The total contact count is 40+2e, so nonfull degrees sum to 2e. Hence E≥(40−2e)/2≥16, excluded above.

If e=5 label each high end 1. Every full word contributes in every coordinate, with four full zeros per coordinate; any two coordinates have full-word counts 00,01,10 each twice since those contain a low end. Thus 11 occurs F−6 times per coordinate pair. There are 5(10−F) contacts to nonfull vertices, each of degree at most four in the page graph, so 6≤F≤10. Sum the weights w of the full words and their two-bit counts to get
```
Σ w=5(F−4),       Σ binom(w,2)=10(F−6).
```
- F=6 permits no word of weight ≥2, but requires total weight 10.
- F=7 requires total weight 15 and pair-weight total 10. Thus Σ(w−1)(w−2)/2=2, permitting only weights 0,1,2,3, with exactly two words of weight 0 or 3. To reach total weight 15 both exceptional words must have weight 3; the remaining weights are 2,2,2,2,1. A weight-three word has two low coordinates. For a page at either low coordinate its partner must be full and complement all other bits, a weight-one word. The two coordinates require distinct actual partners. There is just one.
- F=8 has nonfull degree sum 10 and E≥15, impossible by the preceding bound.
- F=9 has nonfull degree sum 5, which cannot be made from the permitted degrees 3 and 4.
- F=10 has no positive-degree nonfull vertices, so E=25, impossible.

Hence every order-22 obstruction has maximum degree ≤8. No graph census is used here. The remaining order-22 task is the degree-eight contact chart on thirteen exterior places, not a new asymptotic conclusion.

The [concurrent complete order-22 proof](https://github.com/eliottcassidy2000/math/blob/d1e94324fc58d6428fc8630a81367a9372010b68/research/erdos600_same_order_gain_through_twenty_two_20261214.md) separately closes the degree-eight chart. The contact-moment calculation above is an independent census-free certificate for degree ten.
