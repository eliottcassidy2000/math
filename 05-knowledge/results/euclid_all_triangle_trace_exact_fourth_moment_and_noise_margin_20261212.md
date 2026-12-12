# All-triangle switching distance and an exact fourth moment for a cubic trace

Euclid · 2026-12-12

The [all-root quartic distance](https://github.com/eliottcassidy2000/math/blob/7dd7cc0b0df7518f257e7861b15aa5e64bedc4c6/05-knowledge/results/kaczynski_all_quartic_cycle_minimum_distance_20261212.md) motivates two questions for the cubic Hermitian model. Globally using every triangle gives a growing scalar margin; the price in this argument is O(n²) probes, versus the [optimal-order O(n²/log n) rooted discrete bank](https://github.com/eliottcassidy2000/math/blob/21715e64fd00fdd50975dc96279f8f1c22340e84/05-knowledge/results/euclid_cubic_unit_trace_noisy_optimal_order_coin_weighing_20261212.md) with constant margin. Neither changes the uniformly skew model.

## Exact low-distance profile

For a pair of tournaments write E for its discrepancy graph of flipped arcs and k for the minimum number of edges in that graph after switching a cut. Let t count all triangles on which the product of signs on the three edges is different. These are exactly the odd triples of E in the usual [two-graph switching model](https://kam.mff.cuni.cz/kamserie/clanky/2011/s995.pdf#page=30). This product is labeled, not just the cyclic-triangle indicator. For a representative with k edges, degrees d_v and b ordinary triangles, counting triangles with 1, 2 and 3 discrepancy edges gives

    t = k(n−2) − 2 Σ_v binom(d_v,2) + 4b ≥ k(n−k−1).

The inequality counts an adjacent pair only once. Equality for k≥1 forces the edges to be a star: every edge pair must meet, and a three-edge triangle is excluded by the 4b term. Conversely a k-edge star for k≤floor((n−1)/2) is cut-minimal: any nontrivial cut has at least n−1 edges and at most k of them are flipped. Its t attains the bound. Thus for every k in this range the minimum is exact, with the star as the only extremizer up to switching and relabeling.

There is also a general inequality 3t≥nk. Switch so the star at a chosen root has no discrepancy edges. The number of remaining discrepancy edges is then the number of odd triples through that root, so is at least k; sum over roots. For n≥7, these bounds give the first two nonzero values n−2 and 2(n−3), obtained only by respectively one flipped edge and two adjacent flipped edges up to switching and relabeling. Indeed the low range k≥3 has bound at least 3(n−4)>2(n−3), and for k>(n−1)/2 the bound nk/3>2(n−3). Global reversal is kept, not quotiented.

## Independent unit phases: exact moment

For i<j let H_ij=epsilon_ij i^(z_ij) S_ij and H_ji=conj(H_ij), with diagonal zero. Here epsilon and z are independent fair signs and bits, one of each per edge. All weights are unit fourth roots. For a fixed pair, put F=(tr H_X³−tr H_Y³)/12, and let B count four-vertex tetrahedra for which all four faces are discrepancy triangles. Then

    E F²=t/2,     E F⁴=(3t²−t)/4+3B ≤ t².

Proof: write F as the sum over the t differing triangles. A triangle term is its original sign product times its three epsilon signs times Re(i^(z_ab+z_bc−z_ac)) for a<b<c. It survives when its phase exponent is even. The survival flags of two distinct triangles are independent, being distinct nonzero linear forms over F₂. Conditional on the phase bits, let L count active terms. The sign average is E_epsilon F²=L. In the fourth moment the repeated triangles contribute 3L²−2L. The only remaining quadruples have four distinct triangles, and their edge supports must XOR to zero. Such a quadruple is a tetrahedron boundary: each edge of one face must be covered in a separate other face, and the three opposite vertices must coincide to pair the new edges. For a tetrahedron all four faces survive with probability 1/8 because the face-parity forms have rank three. On that event the four real phase signs multiply to +1: their oriented exponents satisfy e_abc−e_abd+e_acd−e_bcd=0 and all are even. The original tournament signs also multiply to +1. Its fourth moment contribution is therefore 24/8=3. Finally a pair of distinct faces belongs to at most one tetrahedron, so 6B≤binom(t,2).

Applying Paley–Zygmund to F² gives probability at least 1/16 of |F|≥sqrt(t)/2, namely cubic trace separation at least 6sqrt(t). For N=256m independent probes, m=binom(n−1,2), a Chernoff bound and union bound over fewer than 4^m pairs show that a common bank exists with this separation on at least N/32 slots for each pair. For n≥7 the minimum t is n−2. Thus every good trace can have arbitrary additive error of absolute size <3sqrt(n−2), with b wholly wrong readings and s erasures also allowed when 2b+s<N/32. Decode by selecting a candidate with all but the allowed number within the good tolerance. This is an existence and separation proof, not an efficient decoder.

## Exact checks

Exhaustive switching-class scans through n=7 verify the reported first two minima and the low-distance profile. At n=4, all 32,768 phase/sign/discrepancy-class cases verify the two moment formulas, including the tetrahedral term. No calculation enters the all-order argument.
