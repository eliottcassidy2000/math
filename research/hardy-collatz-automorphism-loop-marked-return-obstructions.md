# Collatz versus finite automorphism loops: what a reduction would have to preserve

The linked [Hajiaghayi–Yun preprint](https://arxiv.org/abs/2612.22610v2) concerns approximation bounds for Group Steiner Tree and Directed Steiner Tree. It does not supply a Collatz-to-group-tower reduction. These are different questions at present:

1. The [usual Collatz conjecture](https://arxiv.org/abs/1909.03562) asks whether every positive orbit reaches 1. Its negation can mean a noncanonical cycle **or** an orbit that never repeats (hence goes to infinity in the sense of eventually leaving every finite set).
2. [Kourovka 11.123](https://arxiv.org/html/1401.0300v52) asks whether a finite starting group can produce infinitely many pairwise nonisomorphic types. This is the escaping-tower question, not the finite-cycle question.
3. A separate question is whether the map [G]→[Aut G] on finite abstract types has a cycle of least period at least two. Any such example must be centerful at every stage: once a stage is centerless, the subsequent stages are centerless and their orders strictly increase until a complete group is reached (the canonical inner map is injective). See [Thomas, The Automorphism Tower Problem](https://sites.math.rutgers.edu/~sthomas/tower.pdf) for the standard centerless/marked tower framework.

## Exact obstructions to a literal dictionary

Ordinary Collatz indegree is at most two (one even predecessor 2n, at most one odd predecessor). The type [C₂] has at least three distinct predecessors [C₃], [C₄], [C₆]. Thus the full directed graphs cannot be isomorphic. Even a one-way injective edge-preserving embedding of ordinary Collatz would already furnish a period-three finite group cycle by embedding the known 1→4→2→1 cycle. A reduction aiming to compare *unknown* cycles should at least contract that known cycle first.

No-nontrivial-group-cycle has a universal quantifier over finite, decidably checkable cycle certificates, whereas general Collatz convergence asks for a terminating-time witness for each input. This is not a logical impossibility theorem about equivalence. It says that matching finite cycles alone leaves the escape clause untouched. The closer formal group analogue of full convergence is the conjunction of eventual abstract repetition and no nontrivial periodic orbit, not the latter alone; even that observation does not produce a simulation.

## Genuine group-side reduction: the marked return splits, but not generally as a direct product

Suppose G₀,…,G_(m−1),Gₘ≅G₀ is a finite abstract cycle, and fix a return identification. Compose the canonical inner maps around it to obtain F:G₀→G₀. For any sufficiently large k, set K=ker F^k and H=im F^k. Then
```
G₀ = K ⋊ H,    K ≤ Z_∞(G₀),    F|_H is an automorphism.
```
This is more information than the abstract cycle of group names. Kernels and images stabilize by finiteness. The restriction to the stable image is surjective, hence bijective. Each g can be written as a kernel element times an image element by lifting F^k(g) inside H under F^k|_H. Their intersection is trivial. For the hypercentral claim, the kernel of j canonical inner steps lies in Z_j(G₀): its image after j−1 steps is central, so every commutator with an element of G₀ is killed after j−1 steps; induct on j. Identification choices do not matter to this inclusion.

Use the same construction coherently at all cyclic phases, obtaining K_i,H_i. Inner maps take H_i isomorphically onto H_(i+1) because these are exactly the stable images of the predecessor compositions. If H_i happens to be normal at one stage, it is normal at every stage: G_i=K_i×H_i, and multiplying a stable factor by a central element in K_i does not change its inner automorphism. In detail K_i is characteristic by naturality of iterated inner maps, so any automorphism of G_i sends h∈H_i to (z,h′) with z∈Z(K_i) because it centralizes K_i. Thus Inn(H_i) is normal in Aut(G_i). In the direct case H_i is centerless (its center would lie both in Z(G_i)⊆K_i and in H_i), and K_i is the hypercenter. Restriction to G_i/K_i≅H_i is onto Aut(H_i) because automorphisms of H_i extend via the direct product. Its image on H_(i+1) is Inn(H_i); its image on K_(i+1) centralizes Inn(H_i), hence is trivial by centerlessness. Therefore H_i is complete. If Hom(H_i,Z(K_i))=0 at all stages (e.g. H_i is perfect), each tower step splits as Aut(K_i)×H_i, so the periodic behavior reduces to the nilpotent factors in that case. Without that condition, central twists are possible; and without normality there need not be a complete direct factor at all.

## Explicit obstruction: D₈ is an abstract self-loop but not a marked stop

The [finite p-group literature](https://www.dma.unina.it/~cutolo/papers/JGT06.pdf) singles out D₈ as the classical centerful example G≅Aut(G). For clarity D₈ here has order 8. Write r⁴=s²=1 and srs=r⁻¹. Every automorphism takes r→r^u for u odd, and s→r^v s. The automorphisms r↦r, s↦rs and r↦r⁻¹, s↦s satisfy the dihedral relations and generate all eight, giving the abstract loop. Its inner map has order-four image and order-two kernel, so it is not a marked stopping edge.

Under the identification sending those two particular automorphisms to r and s, the marked return sends r→r², s→s. All other identifications replace that by r→r², s→r^v s for v mod 4. After two returns the image is exactly ⟨r^(3v)s⟩, a nonnormal reflection subgroup, and the eventual kernel is ⟨r⟩. Thus this smallest centerful example already forbids treating a stable marked image as necessarily normal or canceling it as a complete direct factor. The four possible stable reflection groups depend on the return marking, though the abstract type loop does not.

This yields a concrete test for a proposed reduction: preserve the abstract cycle notion separately from the marked inner maps, decide how to collapse the known positive Collatz cycle, and deal with nonrepeating orbits in addition to periodic ones. Neither equivalence nor either open statement is proved here.
