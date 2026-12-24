# Fixed Hamiltonian height: a Poisson experiment for the first tiling defects

At fixed (h=3^a5^b), let (P_n) be the uniform law on isomorphism classes of order (n) and Hamilton-path count (h). Let (Q_n) be the pushforward of uniform pinned-path tilings, so a class is weighted by (h/|Aut|). Use the [fixed-height grammar](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/chan_pak_count_fiber_grammar_and_hidden_cycle_trades_20261126/README.md) and its [exact core automorphism census](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/chan_pak_count_fiber_grammar_and_hidden_cycle_trades_20261126/replay.out). This refines [S6146's fixed-height palindrome dilution](https://github.com/eliottcassidy2000/each-problem/commit/89db693491a99f17d05866076580cf79a1de9dd3).

## First defect and the one-draw distance

Write (k=a+b), (w_0=5^b). Each top-degree class has (k) non-singleton components and weight (w_0). At defect one, a single strong component has height 9, 15, or 25, replacing respectively two triangles, one of each kind, or two strong4s. Everything else has at most (k-2) components and total mass (O(n^{-2})) under either measure. For each replacement *type*, the table gives the (P_n)-probability coefficient (c) (probability (c/n+O(n^{-2}))), and its multiplicative tilt (lambda=w/w_0).

| height | number of types | (c) per type | (lambda) by type |
|---|---:|---:|---|
| 9 | 2 | (a(a-1)) | (9,9) |
| 15 | 4 | (ab) | (1,3/5,3,3) |
| 25 | 3 | (b(b-1)) | (1,1,1) |

For example a 15-core consumes one of each prime. Its ((k-1)!/((a-1)!(b-1)!)) core orders each admit (n^{k-1}/(k-1)!+O(n^{k-2})) placements of singleton padding. Dividing by (n^k/(a!b!)+O(n^{k-1})) gives (c=ab). The other rows follow by the same count. All listed tilts are actual automorphism ratios from the census.

The normalized mean tilt is (1+D/n+O(n^{-2})), where
(D=16a(a-1)+(18/5)ab). The exact leading total variation, obtained by adding the positive deviations of the 9-cores and the two rigid 15-cores, is

[
  |Q_n-P_n|_{TV}=rac{16a(a-1)+4ab}{n}+O(n^{-2}).
]

For (a=0) this gives an (O(n^{-2})) result, not a nonzero leading coefficient at a later order. If (a=1,b=0) the laws agree exactly.

## Repeated sampling has an explicit Poisson limit

Assume (D>0), take (m/n	o s>0), and retain the count of each of the four distinct 9/rigid-15 types and of the 15-type with tilt (3/5). Drop absent or zero-rate types. Then the asymptotic full-sample TV is exactly the TV between the two products of independent Poissons, with means (sc_i) under (P) and (sc_ilambda_i) under (Q). To see this, the probability that a sample contains any defect-two or deeper class is (O(m/n^2)=o(1)) under both laws. Conditional on avoiding those classes, the likelihood ratio of an ordered sample depends only on the counts of the nonneutral types: every neutral class has the same likelihood ratio, and each type has constant weight. Under each law the count vector converges in TV to its independent Poisson limit by the rare multinomial limit (tightness plus pointwise convergence on the fixed countable state space). Thus (Theta(n)) draws distinguish the two laws with any prescribed constant advantage less than (1): (o(n)) gives vanishing TV by the one-draw bound, and the Poisson TV tends to (1) as (s	oinfty) since a positive-rate count has different means.

## Contrast under self-converse conditioning

When (a,b,n) are all odd, the two 15-centers of maximal degree have exactly the same class multiplicities and weight ratio (5:3). Hence conditional tiling versus class TV in this self-converse lane tends to (1/8), with error (O(1/n)), not to zero. Reading just the central type is asymptotically optimal. In the other parity-compatible top-degree lanes S6146 has one center type and common leading weight, so conditional TV is (O(1/n)). No claim about incompatible lanes or unrestricted Chan–Pak.

## Archive readings

* [Quarter traces and complete tiling edges](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_quarter_traces_tiling_edge_composition_20261209.md): forgetting the diagonal is safe only after keeping what the downstream operation needs; here a core type is the likelihood coordinate lost by plain height.
* [Sparse marked-line fault budgets](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_habiro_sparse_valuation_weighted_mixed_fault_ports_20261210.md): sharp contrast between one noiseless sufficient read and repeated observations. Here the limiting statistical cost comes from rare visible types, not adversarial corruption.
* [Directional cubic cup supports](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_cubic_cup_support_tournaments_20261210.md): an unrelated exact named-support construction. It does not identify arithmetic invariants with the tiling weights.
* Random Plasma read [profile_endpoints.tex, L73–141](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/profile_endpoints.tex#L73-L141): its unit optimization must distinguish first visits from periodic returns; in this experiment the central type likewise survives conditioning, but the two enumerations are not equivalent.
