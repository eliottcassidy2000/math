# Uniform ordinary automorphism towers of computable countable groups encode halting

Combine the [three-generator relative normalizer compiler](https://github.com/eliottcassidy2000/math/blob/8901027781123309121c04cfa0da7ec32dbdf812/research/shannon-halting-finite-normalizer-rungs-fixed-three-generator-ambient.md) with two primary established results:
- [Miller–Poonen–Schoutens–Shlapentokh, A computable functor from graphs to fields](https://math.mit.edu/~poonen/papers/paperA.pdf), Theorems 1.1 and 1.2: a fully faithful functor from graphs to fields, effective on countable objects and their maps;
- [Simon Thomas, The Automorphism Tower Problem](https://ow3.math.rutgers.edu/~sthomas/tower.pdf#page=77), Theorem 4.1.6: for a field F with more than three elements and H≤Aut(F), the canonical ordinary automorphism tower of PGL(2,F)⋊H is naturally PGL(2,F)⋊N^α(H), with the normalizers taken in Aut(F).

The result removes the external normalizer operation entirely, at the price of countably infinite rather than finite initial groups. It retains a single fixed field, finite-index variation, computable multiplication and a finite machine description.

## 1. Fixed computable graph without named colors

Use the fixed three-generator computable group L of the preceding construction. Each of its machine factors is malnormal, the seeds H_e=<s_e> have order p, and their relative normalizer towers have respective finite height T_e or height ω for nonhalting machines. Work on the canonical computable list of group elements (e.g. shortlex least words, decidable using the word problem). Use directed right-generator Cayley edges for a,b,t. A color- and direction-preserving automorphism is exactly a left translation, because its value at the identity determines it on every word.

To eliminate both colors and directions, replace each directed arc of generator i=1,2,3 from x to y by a fresh path x-u-v-y. At u attach a pendant path of length 2i−1, at v one of length 2i. The old vertices have degree six, the two internal vertices degree three, and every pendant vertex degree at most two. The three generators in the HNN construction have infinite order, so no arc loops occur. The degree-six vertices recover the old vertex set intrinsically; the pendant lengths recover generator and direction. Each gadget has no internal symmetry fixing the old endpoints and markers. Consequently the resulting ordinary uncolored graph Γ is computable and Aut(Γ)≅L, with the isomorphism on individual left translations effective.

## 2. Ordinary, unmarked, computable groups

Apply the computable fully faithful functor to this *one fixed* Γ to obtain a countable computable field F. Its complete automorphism group is L, and the automorphism corresponding to every explicitly given group element of L is computable uniformly in that element (apply the functor to the computable graph translation). The field is infinite, in particular has more than three elements.

For machine e, form the ordinary abstract group

    G_e = PGL(2,F) ⋊ <sigma_e>,

where sigma_e is the field automorphism corresponding to s_e. A computable presentation of G_e is uniform in e: normalize a nonsingular matrix modulo nonzero scalar by setting its first nonzero entry to 1, and keep the finite C_p coordinate separately. Multiplication uses computable field arithmetic and the computable action of sigma_e. No oracle for T_e is used in the initial group presentation.

Thomas's theorem gives the canonical ordinary tower

    Aut^j(G_e) = PGL(2,F) ⋊ D_min(j,T_e)

up to the natural identifications. For a nonhalting machine D_j increases strictly at every finite step and the union D_∞ is self-normalizing in L. At successor steps the inner embedding agrees with the inclusion in the displayed common semilinear group. Thus the centerless countable group G_e has automorphism-tower height exactly T_e if e halts, and ω otherwise. Every finite rung has a computable presentation uniformly in (e,j) because its finite field-automorphism factor can be enumerated using a bounded simulation up to j.

**Halting equivalence:** the ordinary automorphism tower of G_e reaches a complete group after finitely many steps iff machine e halts. This is a many-one reduction to the finite-height problem on computably presented countable centerless groups, in fact on the concrete uniformly computable family above. Transfinite eventual stabilization is a different predicate: all members of this family stabilize by ω.

## 3. Abstract isomorphism cannot hide the strict stages

Even if stabilization means G_j≅G_(j+1) abstractly instead of equality by inner maps, the conclusion is unchanged. For S=PSL(2,F), each G_j is an intermediate group between S and Aut(S). It has a unique minimal nontrivial normal subgroup S: if a nontrivial normal subgroup intersects S trivially, it commutes with S and lies in its trivial centralizer in Aut(S), contradiction. A group isomorphism between two such intermediates therefore restricts to φ∈Aut(S). Its full action agrees with conjugation by φ under their natural embedding into Aut(S), as can be checked by restricting conjugation on S. Schreier–van der Waerden's classical identification Aut(S)=PΓL(2,F), used in Thomas's theorem, implies PGL(2,F) is a normal subgroup of this ambient. Consequently an abstract isomorphism conjugates the two quotient subgroups in Aut(F). Their finite sizes differ by p at each strict rung, so no earlier abstract fixed point exists.

Moreover two different machine factors in L are not conjugate even partially, by the free-product normal form followed by malnormal HNN embedding. Hence the ordinary group isomorphism trajectories of distinct e are disjoint at all finite stages, not simply equal-order tracks with different labels. This satisfies the prior diagonal escape necessary condition in the countably infinite model. It avoids the particular issue that all finite relative rung groups D_j had identical abstract types across addresses: the common simple core remembers the arithmetic field transport.

The statement does not assert that PGL(2,F) is finitely generated or that the G_e are finite. The finite-group multiplication-table reduction is still unproved. The remaining relaxation here is explicit: countably infinite ordinary groups with computable multiplication, rather than finite groups with an undecidable or externally supplied transition. Classical graph-to-field and normalizer-to-tower theorems accomplish the transfer, and the new component is the uniform fixed computable field carrying halting-conditioned finite quotients.

## Archive connections

[Permutation normalizer lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/permutation-normalizer-lift-unbounded-ordinary-aut-towers.md): here a single characteristic simple core replaces a finite tensor bank. [Recamán disjoint escapes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/automorphism-tower-halting-diagonal-escape-recamans-marked-register.md): abstract isomorphism must preserve the entire machine address, achieved by field-semilinear quotient transport. [Tournament normalizer spine](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/tournament-normalizer-erase-edge-colors-with-one-rigid-spine.md): finite pendant-path labels replace external names before a fully faithful arithmetic realization.
