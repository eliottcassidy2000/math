# 000132 — prime quartic Smith rigidity below two-thirds via a three-overlap repair

Cycle 199/223. Independent combinatorics. Previous work proved exact prime-cubic threshold near 2/3 and general d=4 threshold >2/3 with a composite coset obstruction. For prime d=4, we now improve the sufficient threshold toward the half-density boundary, without claiming optimality.

Let A⊂F_p, m=|A|. For incidence of four-element multisets from A of prescribed sum s, the cokernel is cyclic of order 4p whenever
9m>5p+3.
This improves generic |A|>2p/3 to asymptotic 5/9 for prime moduli. A lower obstruction at m=(p+1)/2 is exhibited below; the intermediate sizes are not closed here.

## Overlap-repaired additivity
Since m>p/2, A+A=F_p, so any two equal-sum pairs can be completed by a common pair of allowed residues to a four-tuple of sum s. Thus difference D_g=e_(x+g)−e_x is well-defined for each g and any x,x+g∈A, as in 129. The difficulty is establishing additivity if no single triple intersection exists.

For q define X_q=A∩(A−q), |X_q|≥2m−p. Define
G_q=A−X_q
and H_g=A−g−X_g.
If t∈G_q, there is x with x,x+q,x+t∈A; hence D_q=D_t+D_(q−t). If u∈H_g, there is x with x,x+g,x+g+u∈A; hence D_(g+u)=D_g+D_u.

By Cauchy–Davenport, every G_q,H_g has size at least min(p,3m−p−1). For arbitrary g,h choose
t ∈ G_(g+h) ∩ G_h ∩ (h−H_g).
The condition 9m>5p+3 makes the sum of their sizes exceed 2p, guaranteeing this common t. Now
D_(g+h)=D_t+D_(g+h−t)
=D_t+D_g+D_(h−t)=D_g+D_h.
Thus the single missing triple is repaired by three overlapping two-pair charts. No individual original triple intersection is presumed. Additivity forces e_a=G₀+aD, pD=0, 4G₀+sD=0. The reverse map to this group is onto, so the relation matrix has determinant4p and gcd(4,p,s)=1 for p odd. This proves the claimed exact torsion at the sufficient threshold.

## Sharp known lower boundary in the prime group
At m=(p+1)/2 take the interval A={0,…,(p−1)/2} and target s=p−1. Integer four-sums lie in [0,2p−2], so s has just one representative in range. The nonzero map e_a↦4a−s into Z kills all tuple relations, giving a free quotient. Translating by c with 4c≡−s mod p changes to zero target. Hence even over primes m=(p+1)/2 does not universally suffice; the upper proof at 5/9 leaves a real finite-density gap, rather than an unsupported claim of exact optimality.

For d≥5 the earlier three-pair completion already handles every m>p/2 exactly; the quartic obstruction occurs because only two fillers are available, whereas comparing equal-sum triples needs three offsets plus two fillers. The new argument repairs this by choosing an intermediate phase in three sumsets.

## Fresh roots
* [Three-way rotation and mixed trace interval receipts](../05-knowledge/results/three_way_rotation_mixed_trace_collatz_receipts_chanpak_intervals_20261209.md): retain three endpoint charts and obtain the common intermediate condition rather than assuming separate overlaps glue.
* [Signed window random sumset reflection components](../05-knowledge/results/kaczynski_signed_window_fibers_random_sumset_and_reflection_components_20261211.md): difference transport can be described by a genuine matching/cut graph.
* [Davenport XOR projective lattice](./weil-davenport-xor-physical-weight-variance-and-projective-lattice.md): finite-field additive expansion controls the actual span of named witnesses.
* The legal degree-four residue model is distinct from the higher-degree prime-factor width obstacle in the live Andrica discussion. This is an exact abstract repair, not a proof of prime adjacency.
