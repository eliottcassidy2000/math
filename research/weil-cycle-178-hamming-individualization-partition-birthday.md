# Named Hamming individualization: exact stabilizer census and a four-symbol crossover

2026-12-23 · cycle 59/223 · 000178. Read [pinned graph-isomorphism README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000178-graph-isomorphism-n-log-n/README.md), including the rooted rook board, deduction versus branching and affine-group caveat. This is a separate exact base-size/counting model, not a proof of the general algorithm.

## Stabilizer law
H(d,q) has vertices [q]^d, edges Hamming distance one. Its full graph automorphism group is S_q wr S_d: after sending the image of the zero word to zero, the neighbors split into d coordinate classes (q−1 clique vertices each, or singleton for q=2); distances to zero and each such neighbor determine all coordinates. Thus every automorphism is coordinate permutation and alphabet relabeling.

For an ordered k-tuple of marked words (repeated words allowed), each coordinate column has an equality partition π of [k] into r(π) blocks, 1≤r≤q. Let m_π be the number of coordinates with that partition.
Then
|pointwise stabilizer| = product_π [ (q−r(π))!^(m_π) · m_π! ].
Indeed a coordinate can map only to a column with the same labelled equality partition, and the chosen mapping of its used symbols is forced; each remaining symbol can be permuted freely. These choices are independent.

Consequently the least positive base size is the least k≥1 for which A=S(k,q−1)+S(k,q)≥d (S are Stirling numbers of the second kind). A marked base requires at least q−1 used symbols in every column and pairwise different partitions; both conditions suffice. A pairwise-distinct partition assignment with a repeated whole word could delete that duplicate without changing the stabilizer, so minimum base size agrees with the usual distinct-word definition.

Exact ordered k-tuple base count is (A)_d (q!)^d; for k independent uniform words probability is ((A)_d)(q!/q^k)^d. More generally, for any profile (m_π) summing to d, the count is d! / product m_π! times product [(q)_{r(π)}]^(m_π). This is also a complete exact distribution of the stabilizer order.

Examples: H(3,3) on 27 vertices needs 3 named marks; H(3,5) on 125 vertices needs 5. For binary d≥1 its exact base is 1+ceil(log2 d), not the random threshold twice the logarithm. For the q=3,d=3,k=3 example A=4 and 5184 ordered bases of 19683 marks, exactly 64/243.

## Random base transition
Write g=A q!/q^k=P(a column has at least q−1 distinct symbols). Then success = g^d product_{j=0}^{d−1}(1−j/A). For q fixed and d→∞, as k→∞, A~q^k/q!. For q≥3, 1−g ~ C(q,2)((q−2)/q)^k, by inclusion-exclusion over missing pairs. Thus the two scales of failures are d((q−2)/q)^k and d²/q^k (first zero for q=2). If these stay bounded, the logarithm of the probability is
− C(q,2)d((q−2)/q)^k − (q!/2)d²/q^k + o(1)
(the first term is identically zero for q=2); follows from Taylor expansion since d/A→0. The leading threshold is k~max(2/log q, 1/log(q/(q−2))) log d for q≥3; binary k~2 log_2 d. Below the larger scale by a diverging additive amount probability tends zero, above by a diverging amount tends one.

For q=3 collision dominates; for q≥5 missing alphabet dominates. Exactly q=4 has both mechanisms at the same scale, since q−2=√q only then. If d/2^k→λ finite, probability tends exp(−6λ−12λ²). This supplies the concrete 3→4→5 transition: at 4 the unobserved symbol freedom and inter-coordinate confusion survive together, rather than one merely being a larger number. The subgroup S_n acting on tournament arc sites is generally much smaller than this full Hamming group, so these are not exact A000568 base counts.

## Replay
Explicitly enumerated every marked tuple and every wreath-product automorphism for (q,d,k)=(2,3,3),(2,4,2),(3,2,3),(4,2,2). 470,280 tuple/group tests. Stabilizer histograms:
(2,3,3): {1:192,2:288,6:32}.
(2,4,2): {4:96,6:128,24:32}.
(3,2,3): {1:432,2:288,8:9}.
(4,2,2): {8:144,12:96,72:16}.
All match the product formula. One can replay by taking all column equality words in first-appearance order, multiplying the unused-symbol factorials and identical-partition multiplicity factorials, then checking all coordinate and alphabet permutations directly.

## Archive connections
- [Oriented/directed graph metagraph hierarchy](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/directed-graph-metagraph.md) uses Hamming quotients of binary and ternary arc registers; exact marks clarify when the larger ambient symmetry is gone before any quotient.
- [THM-432 unit-distance product crossover](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-432-unit-distance-product-crossover-hamming-tie.md) identifies the 27-site H(3,3) planar product. The same graph's base requires 3 marks; H(3,5) at 125 requires 5, without claiming a planar unit-distance realization.
- [THM-2330 partition-lattice Gordian lift spectrum](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-2330-partition-lattice-gordian-lift-spectrum.md) shows lost marked partitions can hide global lift cost. Here the column partition formula gives exactly the lost permutation factor, independent of metric.
- [Shannon's rook phase-bit gap](https://github.com/eliottcassidy2000/math/blob/main/research/shannon-rook-weighted-metagraph-optimal-phase-bit-excursion-gap.md) uses unequal-radix K_n□K_(n+1); coordinate permutations between unequal alphabet sizes are forbidden, so the stabilizer product applies separately in each radix class. The extra phase memory is a different refinement than individualization. No mixing-gap inference.

No general graph isomorphism runtime, automorphism tower or open conjecture is established.
