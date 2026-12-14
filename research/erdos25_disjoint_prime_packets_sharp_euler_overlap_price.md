# The sharp Euler overlap price for disjoint prime packets in Erdős #25

The [previous prime-packet theorem](https://github.com/eliottcassidy2000/math/blob/62593754d2021b18dffa8249b5a9350ded9c32ca/research/erdos25_natural_density_disjoint_prime_packets.md) uses a uniform bound on sums of 1/√p inside disjoint packets. This can be replaced by the weaker requirement
```
sup_j Σ_(p∈P_j) 1/p < ∞.
```
As before each modulus has outside support in one packet beyond a fixed core, and powers and residues may be arbitrary. Core parts either divide a fixed B, or satisfy the polynomial-root null-tail condition from the previous theorem. The survivor set has natural density equal to its unactivated Haar measure, for arbitrary finite delays T_m≥m. This covers some systems in which **every** bounded-rank subfamily is finite and the old square-root overlap price is unbounded. Unrestricted Erdős #25 remains open.

## Sharp one-packet bound, with no second moment

Condition on n≡a mod B (ignore any stratum killed by a pure-core row). In one packet P, write u for the outside modulus, and count distinct u first. Let K(P)=∏_(p∈P)(1−1/p)^(−1), and δ be the measure of the packet union. By [primewise compression](https://github.com/eliottcassidy2000/math/blob/86a7e0c7fa04a7a91f755aa5cf7a8711afa52d8b/research/erdos25_primewise_compression_sharp_worst_avoidance_20261214.md), δ is at least the divisibility-union measure with every outside residue centered at zero. In that aligned system, for every selected u the event that the vector of p-adic valuations **equals** the vector of u has probability
```
K(P)^(-1)/u .
```
Here primes in P not dividing u have valuation exactly zero. Those events are disjoint as u varies, and each is contained in its own divisibility cylinder. Thus δ≥K(P)^(-1)Σ_u 1/u over distinct outside moduli. With multiplicities, at most τ(B) rows lie over each u, so
```
δ ≤ W = Σ_(rows) 1/u ≤ τ(B)K(P) δ.
```
For an infinite packet with finite reciprocal sum, the product converges and the proof follows by continuity of product probability and finite-union compression. The factor K(P) is exact even with no u=1: take all u>1 supported on P and zero residues. The aligned union has measure 1−1/K(P), while the sum of raw row masses is K(P)−1. Thus no smaller universal comparison constant can be substituted on this packet. This sharpness statement uses distinct moduli and no core multiplicity.

## Infinite unions and an unbounded-rank example

Uniform boundedness of Σ_(p∈P_j)1/p gives uniform boundedness of K(P_j). Now apply the earlier packet argument: if Σδ diverges or a packet covers its whole stratum, finite CRT prefixes force zero survivors; otherwise the reciprocal row weight is summable and the delayed arithmetic tail is at most (1+1/B)X times its remaining weight. The exact product formula follows in each stratum. Unbounded core powers with polynomial-root labels are truncated as in the earlier paper, since deep core projections have Haar mass tending to zero.

Even without a uniform bound, in a fixed core stratum the same comparison gives the following sufficient criteria: Σ W_j/K(P_j)=∞ forces density zero (for any labeling when W_j is the weight of compatible rows); alternatively, if the packet measures obey Σ K(P_j)δ_j<∞, the same natural density formula holds by the summable arithmetic tail. These statements assume each implicated K(P_j) is finite.

For a strict example, at stage r choose 2^r r! mutually disjoint finite prime packets, all primes above 2r, each with reciprocal mass between 1 and 2. This is possible by divergence of the prime reciprocal series. In each packet retain all products of exactly r distinct primes. At the j-th draw of a new prime, the excluded reciprocal mass is at most (r−1)max 1/p≤1/2. Thus the sum of reciprocals of these squarefree products is at least 2^(−r)/r! per packet, so each stage contributes at least 1 in total row weight. The packet theorem forces zero survivor density under arbitrary residues and delays. The packets can start beyond thresholds tending so fast that Σ1/√p is unbounded (indeed it is at least √(min p) in each). Any fixed support rank contains only the finitely many earlier stages. This example uses no polynomial labels.

## Structural draws

- [Primewise compression](https://github.com/eliottcassidy2000/math/blob/86a7e0c7fa04a7a91f755aa5cf7a8711afa52d8b/research/erdos25_primewise_compression_sharp_worst_avoidance_20261214.md) aligns named p-adic cylinders only after freezing the other coordinates.
- [Conditional CRT tail atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/3c033f3e3bf6ce2f4e807661b9b8094bc1d8fad8/abstract-concepts/disjoint-prime-packets-conditional-crt-tail-density.md) separates within-packet overlap from between-packet independence. The improvement replaces a graded pairwise comparison by disjoint exact valuation profiles.
- [Simplicial carry fibers](https://github.com/eliottcassidy2000/math/blob/bc93ed6d8204a2a305c9dc163c0c6fd040748a60/05-knowledge/results/simplicial_carry_fiber_prescription_20261210.md) likewise distinguish an exact fiber label from the union of all states above it.
