# Cap three on sparse charts: exact cofactor bank and cactus law

This answers the [sparse-chart question](https://app.slack.com/archives/C0CR5PHT4LR/p1797662607514859) attached to the [dense one-bit theorem](https://github.com/eliottcassidy2000/math/blob/1a01dc14f54ce102c1f4d6dda4848e1be8baa844/research/erdos-odd-tournament-cap-three-balanced-rectangle-rank.md) and builds on [Euler's sparse cap-two bank](https://github.com/eliottcassidy2000/math/blob/b864085e97fa713cc0a58e6a362161156bd5850d/research/cap-two-sparse-tournament-cycle-holonomy.md). This is the marked integral-lattice toy model, not a decoding claim for the Lean development.

## Exact bank at arbitrary support and radius

Fix a named outsider chart, a residue sheet modulo four after normalization, and the even entries modulo eight. Write the chart as A+4T modulo eight, where T is binary on the odd-entry bipartite support G and zero elsewhere. Allow exchanged square submatrices Q of order at most h; read min(3,v₂(det)). Define a binary edge vector w_Q by retaining the mod-two cofactor of each odd entry in Q, zero elsewhere. Retain this vector **only when det(A_Q)=0 modulo four**.

The full observation profile has exactly 2^rank(W_h) values, where W_h is the span of the retained vectors. Exactly rank(W_h) queries are necessary and sufficient, even with feedback. Indeed, if the low determinant is nonzero modulo four then its clipped valuation is fixed. Otherwise the third digit of the determinant is an affine bit with linear part w_Q·T: products of two changes are multiples of 16. Each retained vector is a circulation: at each selected row or column, summing its cofactor vector over the odd entries gives det(A_Q)=0 modulo two by Laplace expansion. Thus W_h lies in the binary cycle space. Gauge multipliers 5 at vertices add coboundaries and are invisible. Conversely the full ambiguity, modulo this gauge, is the annihilator of W_h in the dual cycle space. Every linear pattern on W_h is realized by some T, so a basis of queries is optimal. This proof uses only clipped readings: shift penalties of three already make all competing minors irrelevant to them.

The same argument works at any cap b≥2 at the top digit after fixing all lower digits (and fixing even top digits if restricting the unknown to odd support). Replace 4 with 2^(b−1) and retain rows with determinant zero modulo 2^(b−1). The support cofactor vectors do not change; eligibility does.

## The all-odd ambiguity can fail on one hexagon

Now assume absent edges are exactly zero, and write A_e=(-1)^s_e on each support edge. Let B be the ordinary 0/1 support matrix. Since A+4s=2B−A exactly, or by expanding the determinant term by term, on any eligible Q one has
```
w_Q · s = det(B_Q)/2 mod 2.
```
For the term proof let M be the number of odd perfect matchings, k the number whose signed term for A is negative, and z the number whose permutation is odd. Then det(A_Q)=M−2k, det(B_Q)=M−2z, and w_Q·s=k+z modulo two. Eligibility makes M even and k=M/2 modulo two. Hence the dense involution T→T+s is invisible **if and only if** every eligible support minor has determinant a multiple of four.

For an isolated chordless hexagon use A=[[−1,1,0],[0,1,1],[1,0,1]]: det(A)=0, det(B)=2. Its sign class is nontrivial but observable at cap three. Every proper exchange misses that top bit. The all-positive hexagon reverses the answer: det(A)=2 and the bit is invisible. The difference from a rectangle is the permutation sign between matchings, not merely the length threshold.

## Exact family with arbitrarily large loss

Let G be a bipartite cactus, meaning each edge is in at most one simple cycle, with zeros off support. On a cycle of length 2d the two matching terms cancel modulo four exactly when sum(s_e)=d mod 2 around the cycle. Call these cycles eligible.

**The exact read rank at radius h equals the number of eligible cycles of length ≤2h.** A cycle minor reads its own top parity if eligible. For the converse take any square minor with a reference perfect matching M. Every alternative matching differs from M along vertex-disjoint alternating cycles. In a cactus, *all* M-alternating cycles in the minor are pairwise vertex-disjoint: two sharing a vertex would both contain its unique edge of M and hence would share an edge. All their flip choices are therefore independent. The determinant, up to the reference term, factors into one factor for each M-alternating cycle, each factor 1 plus the corresponding signed unit ratio. A noneligible factor has valuation 1, independent of its top bit. An eligible factor has valuation at least 2; if there is any other factor the product is already zero modulo eight. With just one eligible factor and no other factor, the minor sees exactly that cycle's bit. A square minor without matchings has zero determinant. This proves the radius statement, including cacti that share vertices, not only block-diagonal examples.

Thus a chain of arbitrarily many odd-sign squares joined by bridges has full loss, one bit per cycle, even with every exchange allowed. A chain of eligible signed hexagons has no loss once triple exchanges are allowed. The cycle-sign test uses the signed permutation comparison, so the exact rule for a square and a hexagon is opposite.

## Project connections

- [Marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-integral-lattice/README.md): retain the earlier Smith stage, which here determines which cofactor vectors are allowed to read the final digit.
- [Tournament quartic gauge](https://github.com/eliottcassidy2000/math/commit/525422d7cb8b6945bb755e1e00296a4d3450cfde): the four-edge comparison extends to named cycles, with the permutation parity now explicit.
- [Two lattices missing one bit](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3): a missing bit can be an exact fiber, but in the sparse chart that fiber can grow by independent cycles.
- [Guarded ternary addresses](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6): support is fixed before reading the last register; here the lower signed sheet determines eligibility as well.
