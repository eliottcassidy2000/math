# Erdős #25: cyclic private blocks, not independent individual rows

2026-12-10. **Status:** proof of a restricted case of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not a resolution or a Lean claim.

## Block theorem

Partition the delayed rules into countably many blocks B. Each block has a shared core class C_B = a_B mod d_B. Its rules have moduli d_B q_i with that same core residue; their private residues modulo q_i are arbitrary. Suppose:

1. Within a block the q_i form a divisibility chain (e.g. powers of one prime).
2. Every q_i is coprime to every d_B, and q_i,q_j from distinct blocks are coprime. No individual-row coprimality is required within a block.
3. The family of core classes C_B is laminar, allowing repeats, or is a finite union of laminar families.

Let w_B be the Haar probability that at least one private rule in B is hit, before applying the delay, in the inverse limit of its chain of private moduli. Let μ be Haar probability on the inverse limit of the global core quotients. Then the delayed sieve is approximable by finite prefixes and has ordinary density

    ∫ ∏_{B : z belongs to C_B} (1 − w_B) dμ(z).

The same statement holds under a [small-cost carrier cut](erdos25_coordinate_carrier_cut_erdos_20261210.md) that leaves finitely many laminar families. In particular the [joint deep-prefix hypothesis](erdos25_joint_prefix_carriers_erdos_20261210.md) works unchanged when applied to these block cores.

## Why the private correlation is harmless here

The private residue cylinders within any B are laminar. Keep only the distinct maximal ones. Every cylinder has at most finitely many different strict ancestors, since each ancestor modulus is a proper divisor of its modulus, so it is contained in some maximal one. If a rule is deleted in this way, its retained ancestor has modulus d_B q_j dividing d_B q_i, and matches its private and core residues. Thus a delayed hit of the deleted rule is a delayed hit of the retained one. This replacement is exact on the integers, and within every original modulus prefix: a strict ancestor has strictly smaller full modulus. Write R_B for the retained rules in block B. Their private cylinders are pairwise disjoint, and w_B = Σ_{i∈R_B}1/q_i ≤ 1.

For finite prefixes, condition on a core residue. The retained private events within a block are disjoint and their probabilities add; different blocks are independent by finite CRT. This gives the finite product of 1 minus the mass of the retained prefix of a block, wherever its core is active. Its core average converges to the displayed integral by bounded convergence.

For one laminar family merge repeats of a core C and give it weight Σ_{B:C_B=C}w_B. Stop at maximal cylinders where the sum of ancestral core weights exceeds H, just as in the [single-row stopping proof](erdos25_laminar_core_erdos_20261210.md). For a retained finite collection of stops, choose finitely many ancestor blocks and retained private rules whose summed block masses exceed H at each stop. The finite-prefix survivor mass on those cells is at most e^(−H) times their Haar mass, by block independence. The other stop cells can have total mass < ε and cost ≤ εX up to X: every counted hit occurs after the stopping modulus. Outside all stops, the pointwise non-stopped core weight is at most H; integrating gives Σ_{non-stopped B} w_B/d_B ≤ H. Because w_B/d_B = Σ_{i∈R_B}1/(d_B q_i), the non-stopped row tail is summable and the ordinary delayed union bound makes its contribution vanish with the prefix cutoff. This proves approximation. A finite union of laminar families follows by bounding the sum of their prefix errors. Carrier cuts that remove a block by a divisor of its core pay exactly the same endpoint bound irrespective of its private factorization. QED.

## Example and what cannot be forgotten

Take d_B=2 and core residue 0 for each odd prime p, with one block for p. Use private moduli p^k, k≥1, with residue p^(k−1) modulo p^k. These cylinders are disjoint (their p-adic valuations differ), of total mass w_p=1/(p−1). Thus Σ_p w_p diverges and the survivor density is exactly 1/2: all odds survive and finite block products tend to zero in the even slice. The original private rows within any block share p. Moving every private prime to the core instead produces arbitrarily many pairwise crossing cylinders (choose k=1 and different primes), and the all-coordinate projected cost diverges. This illustrates an extension of the earlier *hypotheses*, not a claim that this particular example cannot be solved directly.

Contrast two delayed rules m=6 and 18 with core 0 mod 2 and private residues 0 mod 3 and 0 mod 9. The private root already covers the child, so the ordinary survivor density is 5/6, not the prediction 43/54 obtained by multiplying the two conditional survival factors in the even slice. Over one full period of length 18 there are 15 undelayed survivors; the delayed rules differ on a finite initial segment. In Python 3: `assert sum(n % 6 != 0 and n % 18 != 0 for n in range(18)) == 15`.

## Mechanism and next boundary

The contemporary [cyclic prime-power orbit lift](https://github.com/eliottcassidy2000/math/blob/64899777d29f482c112daca1629c48441e3b8e61/05-knowledge/results/wang_hadamard_permanent_orbit_compression_20261210/CYCLIC-LIFT.md) uses the subgroup chain to replace a full combinatorial object by an exact quotient at a prescribed prime-power reading. Here a divisibility chain gives a different exact replacement of private hit sets: retain maximal marked cylinders, then multiply only across coprime blocks. Like July’s [tail-overlap sidecar](https://github.com/eliottcassidy2000/math/blob/cec2a1da0f6ce5618a64a2f7dcb55218ac897c0e/01-canon/theorems/THM-2182-endpoint-grid-product-and-tail-overlap-sidecar.md), an independent product requires identifying the true factors first. No permanent theorem is a dependency.

The argument does not handle arbitrary overlapping private blocks. The missing substitute is a uniformly small delayed integer count for private hits in terms of their periodic union mass, not the possibly much larger sum of per-rule masses.

## Bounded-overlap extension beyond a chain

In fact the same block proof works for nonchain private moduli. In each block delete every private cylinder properly contained in another one. Containment again implies divisibility, so this is exact before and after the delay and preserves each prefix. Write R_B for the resulting maximal private cylinders and let w_B be their union mass. It is sufficient that a single constant L, uniform in B, satisfy Σ_{i∈R_B}1/q_i ≤ L w_B. This holds, for example, if every point belongs to at most L retained private cylinders, or if the retained cylinders split into at most L laminar families. The property is required for each full block, not separately for a moving finite set of blocks.

The finite-prefix formula now uses the union mass of the retained prefix in each block, not its sum. These masses increase to w_B, and the finite witnesses at chosen core stops use those prefix union masses. For the unstopped part only, the sum of per-rule reciprocals is bounded by L Σ_B w_B/d_B ≤ LH, so the tail count still vanishes. This is all that changes. The extension includes arbitrary finite private blocks of uniformly bounded size. It distinguishes between knowing an exact union (which inclusion–exclusion can supply in a finite truncation) and controlling the delayed tail by that union mass.
