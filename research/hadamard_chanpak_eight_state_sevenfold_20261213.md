# Eight relabeling states and a physical sevenfold Chan–Pak move

## The thresholds measure different things

The [eight-state optimum](horned_exterior_minimal_tournament_state_orbit_20261213.md) is for relabeling monodromy, not an octet of Hamiltonian paths. Up to degree four, Sₙ is solvable, so a perfect group has no nontrivial permutation image there. Degree five permits A₅, and the [actual exterior](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/) has the five-label transport described in the cited notes. At seven labels the eight-state action uses GL(3,2) and the Paley stabilizer of order 21. Its cyclic subgroup C₇ fixes the marked Paley state and acts as a seven-cycle on the other states (the degree-eight action of PSL(2,7)). Counting Hamilton paths instead of relabeling states is a different action: a group of automorphisms acts freely because a fixed ordered path fixes every vertex.

The old [golden quintic](../05-knowledge/results/golden_quintic_recursive_colors_20261203/PACKET.md), D₅(x)=3, sits on the solvable side even though it also has five labels. With φ=(1+√5)/2, write x=z+z⁻¹, z⁵=φ²; then D₅(x)=φ²+φ⁻². Choosing the fifth root and the fifth root of unity gives the affine order-20 group in that note. A nontrivial perfect group cannot act through this solvable Galois group. Thus the exact 4→5 transition is the first availability of nonsolvable/perfect permutations, not that every quintic or five-label system is nonsolvable.

## The physical move: change the seven-cycle count without changing higher slot counts

Let C be the carousel on Z/7 (arcs with jumps 1,2,3), and P the Paley tournament (jumps 1,2,4). Here is the exact marked packing inventory, with cycles taken modulo rotation:

| Internal block | triangles | pentagons | heptagons | unordered pairs of disjoint triangles |
|---|---:|---:|---:|---:|
| C | 14 | 28 | 17 | 14 |
| P | 14 | 42 | 24 | 7 |

If G(x,y) marks odd cycles by x and uncovered vertices by y, its difference is precisely
```
G_P(x,y)−G_C(x,y) = 7x[1 − y(x−2y)].
```
This is a literal transverse correction: fourteen additional pentagons compensate for seven lost pairs of triangles on x=2y, without changing the triangle count. Only the seven extra spanning cycles remain. By the [Rédei–Berge slot evaluation](https://arxiv.org/abs/2307.05569), P_q(P)−P_q(C)=14q exactly. In the binomial expansion P_q=Σ_j binom(q,j)A_j, where A_j counts ordered covers by j nonempty paths, it follows that A₁ changes by 14 while **every A_j with j≥2 is identical**. The smaller two-reading prefix (175,1638) versus (189,1638) was in [Session 196](../session196/orbit-spectrum/PROOF.md); this is the all-slot identity and its exact suppressed transverse coordinate.

Now let Q be *any* tournament and replace one vertex of Q by C or P, giving the block uniform contacts. Compress every contiguous run of the block on a Hamilton path to one slot. A template with j such slots has A_j choices inside the block. Templates with just one run are exactly the Hamilton paths of Q. Hence
```
H(Q[P])−H(Q[C]) = 14 H(Q).
```
The move is physical at all orders, between named tournaments. It is not a single-arc reversal. It gives a normalized jump of 2H(Q) after dividing by the free C₇ action.

More generally, let k marked vertices have independent C/P block choices. For every set I of marked switches, the mixed finite difference of H is **14^|I| times the Hamilton count after contracting exactly the blocks in I**, with the other blocks left in their chosen settings. Apply the one-block formula successively; contraction commutes across distinct named blocks. Since the remaining block rotations act freely and independently, H is divisible by 7^k, and the mixed difference of H/7^k is 2^|I| times the contracted board's own normalized count with k−|I| blocks. The second mixed term is positive, not an independent free correction. On a directed triangle with two inflated blocks, the four ordinary counts are 3,348,219; 3,378,501; 3,378,501; 3,409,371. Their mixed difference is 588=14²·3.

For one block the normalized +2 is possible exactly when H(Q)=1, that is, Q is transitive (a cyclic triangle contributes two extra paths in the odd-cycle expansion). Then the two readings are just the original 25 and 27. The simple swap cannot provide a +2 at arbitrary heights; what it does provide is **an all-order move with exactly known error in terms of the contracted board**, which can be used in a more complicated construction. A Paley block has the extra order-three symmetry and gives a multiple of 21, so cannot itself witness 7p for prime p distinct from 3; the carousel is the prime-eligible branch.

## Real prime pairs, and why the divide-by-seven approach needs to change its core

Here are exact pairs. The p-side entries specify out-neighbor bitmasks in label order. On the 7p side use the carousel with r fixed attachments; first r bits of the mask say the block beats a fixed vertex, then lexicographic forward bits on the fixed tournament.

| p | p-side out-neighbor masks | 7p | (r,mask) for 7p |
|---:|---|---:|---|
| 593 | 478,348,376,480,136,339,400,294,16 | 4151 | (3,17) |
| 827 | 362,476,113,500,481,450,128,261,68 | 5789 | (3,4) |
| 8069 | 702,312,922,816,224,68,15,874,625,114 | 56483 | (4,12) |

The 7p-side counts were known in the [old prime symmetry scan](../05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/README.md) and [Session 197](../session197/orbit-wildcard/SELF_CONVERSE.md); the present replay places both ends together and applies the continuation law. For n≤11, an order-seven automorphism has just one moving seven-cycle. On the carousel branch the only prime quotients are 593,827 at n=10 and additionally 8069 at n=11. The other branch is Paley as above. This statement concerns the symmetry chart; it does not exclude witnesses without a seven-cycle action.

The normalized carousel slots are (25,234,954,2160,2880,2160,720). All but the first are multiples of 18, so every one-block output has H/7≡7H(Q) mod 18 regardless of order or attachment complexity. The exact port rows giving the three primes are (5,2), (5,3), and (11,17,4), paired with those slots. Ordered-joining both physical sides of any pair to the same tournament supplies the corresponding multiplied pairs indefinitely, without asserting infinitely many distinct prime seeds.

There is no ordinary module realizing even the first two normalized readings (h,P₂)=(25,284), as already proved in the [profile obstruction](../05-knowledge/results/chanpak_moonshine_prime_blocks_20261118/README.md). Our independent replay obtains the exact profiles through seven vertices; for eight or more vertices, the packing evaluation rules it out directly: at n=8 every nonempty packing has at least two blocks, contributing at least four times its P₁ term to P₂, so P₂≥256+4·24>284, and at n≥9 already P₂≥512. Thus the three explicitly paired examples use **different physical cores**, not a pointwise division of the carousel's counted paths. Universal prime placement is still open.

[Executable replay](hadamard_chanpak_eight_state_sevenfold_replay_20261213.cjs) checks path counts, quotient masks, covers and the normal-profile obstruction.
