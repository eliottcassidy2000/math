# A recurrent full ordinary Aut countdown for the e=2 rotating perfect seam

Dec 21. Combine the exact [second center split](automorphism-tower-perfect-rotation-second-center-splits.md), [complete ramp companion](gauss-perfect-rotation-complete-complement-and-third-carry.md), and [fourth ramp and two independent slope reads](automorphism-tower-perfect-rotation-fourth-ramp-and-third-center.md). This is a genuine indefinite family of finite timers (one parameter), not a halting compiler for arbitrary machines. It also retains the actual extra affine factors; treating them as inert labeled copies would give a wrong recurrence.

Fix p≥5, e=2, T≥2, and the minimal-field rotating group G=G_(T,2). Let J be the complete centerless ramp companion from the second rung. Its perfect residual is I=S^(p²), S=PSL_(p²)(F_q), and (J_ab)_p=C_p². Write
F=AGL_2(F_p),  L_r=F_p² ⋊ U(Z/p^r),
with U acting on both coordinates by its residue mod p (so L_1=F).

The actual third step is J×L_T. We prove that every live step thereafter removes **exactly one** digit from r, while adding a full affine factor and applying a binary normalizer carry to the already produced factors. In particular the first centerless rung is **exactly T+2**, and the tower then terminates. Thus this family realizes unbounded finite stopping times using a genuinely repeated ordinary Aut transition, though not independently programmable counters.

## 1. One step on the live cyclic-unit companion

For r≥2, V=F_p²=[L_r,L_r] is characteristic, and Z(L_r)=C_(p^(r−1)) in the principal units. An automorphism acts on V by GL₂(F_p) and on the cyclic unit group by an automorphism preserving its tame reduction. The latter group is U(Z/p^(r−1)), in exponent coordinates of the principal cyclic factor: the tame residue is fixed and the long cyclic exponent is scaled arbitrarily. A crossed homomorphism into V is principal: comparing at the central element −1 gives 2d(u)=(1−u)d(−1). Thus
Aut(L_r)=F×U(Z/p^(r−1)).
The F factor fixes the center of L_r; the smaller unit group acts on that center by exponent scaling, and on its order-p subgroup by residue mod p. This is the e−1=1 case of Gauss's fourth group calculation. It holds afresh for every r≥2.

Suppose there is a complete centerless J and a centerless affine bank Q with (Q_ab)_p=0, as will be verified below. In J×Q×L_r, the live Hom bank from (J×Q)_ab to Z(L_r) is exactly C_p², supplied by the two independent slope rails of J. It is fixed by Aut(J) (inner), and Aut(Q) acts trivially because the Q maps vanish. Including this Hom bank in the actual ordinary Aut therefore turns the new U(Z/p^(r−1)) factor into L_(r−1), while the F factor separates:
Aut(J×Q×L_r) = J×Aut(Q)×F×L_(r−1).
This formula assumes distinguishability of L_r, J and Q, proved next. In particular the smaller unit factor has NOT been artificially selected or externally extended.

## 2. The produced affine bank has an exact normalizer evolution

For h nonnegative and a permutation group P≤S_h define
Q_h(P)=F^h ⋊ P = (F_p²)^h ⋊ (GL₂(F_p)^h ⋊ P).
For h=0 take the trivial group. For every P, its ordinary automorphism group is
Aut(Q_h(P))=Q_h(N_(S_h)(P)).
Proof: let M=GL₂(F_p)^h⋊P. Its largest normal p-subgroup is trivial. Indeed any normal p-subgroup intersects the normal base GL₂(F_p)^h trivially (each GL has trivial p-core). Hence it commutes with that base, forcing its permutation component trivial, and then its whole image trivial. It follows that the largest normal p-subgroup of Q_h(P) is exactly V_h=(F_p²)^h, characteristic. Any automorphism of Q_h(P) acts linearly on V_h, with compatible induced action on M forced by its faithful embedding. The cocycle again is principal using the common scalar −I.

To compute the normalizer of M in GL(V_h), consider the set of images of operators g−1 of rank one for g∈M. If g has a nontrivial permutation of 2D blocks, its difference on one moved block projects to minus identity on that block, so rank≥2. Otherwise g is block diagonal and rank one means exactly one block contributes. Every line in each original block occurs as the image of a transvection. Thus the set of rank-one image lines is exactly the union of the projective lines of the h two-dimensional blocks. Any linear normalizer permutes that union; the maximal linear subspaces lying in the union are precisely the blocks, since summing two nonzero vectors in distinct blocks leaves the union. Hence the linear normalizer is block monomial, and its block permutation must normalize P. Conversely every such block monomial element normalizes M. This gives the formula and proves Q_h(P) centerless (faithful action and inversion).

For the recurrence only 2-groups P occur, so the p-part of Q_h(P)_ab is zero: the derived group includes translations and the base commutators, leaving a quotient of U(p)^h⋊P of order prime to p. The perfect residual of Q_h(P) has trivial centralizer for p≥5: it contains the product of the perfect groups F_p²⋊SL₂(F_p) in every block, and centralizing all translations and all those SL₂ factors forces identity in the affine group. Indeed SL₂(F_p) is perfect at these primes, and inversion generates the translations by commutators.

## 3. Characteristic separation and the exact recurrence

Assume P is a 2-group. The group of simple factors I=S^(p²) in J is characteristic in J×Q_h(P)×L_r. For any automorphism the projection of its image to the latter factors is a normal subgroup whose nontrivial composition factors, if any, would have to include S. But the affine bank has only PSL₂(F_p) and cyclic composition factors (P is a 2-group), and L_r is solvable. S is not PSL₂(F_p), by the much greater rank and field size. Its image in J also belongs to I because J/I is solvable. This proves characteristicity. The centralizer of I is Q_h(P)×L_r and is characteristic. Inside it the perfect residual of Q_h(P) has trivial centralizer in Q_h(P), while L_r has no perfect residual. Thus L_r is precisely the centralizer of that perfect residual, and is characteristic. In the quotient by L_r, J and Q_h(P) are characteristic separately (centralizers of the distinguished I and its complementary centerless factor).

For a split product with this characteristic L_r and a centerless quotient, the automorphism formula is exact: an automorphism induces maps on quotient and L_r, and the remaining lifts are precisely central homomorphisms from the quotient to Z(L_r), because the original two direct factors commute. Conversely any such triple defines an automorphism. Thus all hypotheses of section 1 hold in the actual ordinary group, not merely up to a named mark.

Start with P_0=1. Define recursively P_(h+1)=N_(S_h)(P_h) embedded into S_(h+1) by fixing the fresh address. Then induction gives
Aut^(3+j) G = J×Q_j(P_j)×L_(T−j)   for 0≤j≤T−1,
provided P_j are 2-groups, established next. At j=T−1 the last companion L_1=F is already centerless; equivalently it is absorbed as an extra fixed affine block. Every earlier rung has a nontrivial center: before G3 by the seed/center/split computations, after G3 because Z(L_r)=C_(p^(r−1)). Thus the first centerless rung is exactly T+2.

## 4. The actual factor permutation carry is binary

On 2^a addresses let S_a be a Sylow 2-subgroup of S_(2^a), with its usual iterated binary wreath action (S_0 trivial). It is self-normalizing. Inductively its unique central involution (a≥1) swaps every last-level pair, so its normalizer preserves those pairs and reduces to the normalizer of the preceding Sylow on the pair set. Induction gives S_a itself. For a product of such groups on disjoint orbits the normalizer permutes equally sized orbits and acts by their internal normalizers; unequal sizes are intrinsically distinct.

Throughout P_h there are at most two orbits of each size 2^a, carrying the group S_a on each. Initially this is true. Normalizing merges two identical orbits by a swap, replacing the pair by the next binary wreath S_(a+1). The new incoming orbit comes only from the preceding size, and one fresh singleton is appended. Thus if c_a(h) counts orbits of size 2^a,
c_0'=1+(c_0 mod 2),
c_a'=(c_a mod 2)+floor(c_(a−1)/2)  (a≥1).
All remain 0,1,2. In particular every P_h is a 2-group. This recurrence is exactly the missing justification in treating the added affine blocks as a timer: their actual permutation automorphisms are not independent labels. The group center countdown is p-primary, while its deposited affine blocks obey an ordinary binary carry.

After the first centerless rung, no more blocks are appended. The remaining permutation normalizer tower obeys the same binary carry without the +1 at c_0; it reaches the product of Sylow 2-actions on the distinct binary sizes of T in at most floor(log2 T) rounds, when it is self-normalizing. J stays complete throughout. In particular the ordinary tower reaches a fixed complete type between T+2 and T+2+floor(log2 T), with the exact final group recoverable by this finite digit recurrence. This is stronger than an unbounded family of unspecified stopping times, but still not a machine-controlled halt.

## 5. The fourth operation, marked triangle, and compiler implications

The archive's [f/g Pythagorean tetrahedron](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) keeps the named mixed product 2mn while addition reads the hypotenuse and squaring closes the norm identity. Its [minimal Pascal carry](../05-knowledge/results/hardy_operation_tetrahedron_minimal_pascal_carry_20261211.md) retains a digit that composes through all later gluing. In the ordinary Aut recurrence above the three separate moves are addition on V, multiplication in the unit group, and exponentiation of x. The fourth mixed read is exactly [u,f]=(u−1)f (from the prior ramp/slope calculations): it forces the live scalar reduction before the affine factor separates. But the separated factor does not disappear. Its unmarked permutation geometry is the **binary normalizer carry** just proved, retaining every previously produced block up to its intrinsic orbit type. Thus the actual fourth operation is a combination of the depth read (u−1)f and its deposited affine state; the latter cannot be inferred from the shrinking center alone. No arbitrary reinterpretation of the historical f or g symbols is needed.

This also transfers the [Recamán landing distinction](../05-knowledge/results/recaman_852655_landing_gates_20261201/README.md): the live register always decreases, but every old visit leaves a real affine block. The subsequent permutation carry is an intrinsic automorphism operation, NOT the external relative-normalizer reset used in the earlier theorem. The perfect residual names the persistent original chart and separates prior affine blocks from the live unit rail.

Scope: p≥5, e=2, T≥2, all recurrences ordinary Aut. Other e (where shear order grows and the fourth group has a genuinely new nonabelian companion) and the ternary group p=3 require separate analyses. This timer has one predetermined destination and no branch/zero-test controller beyond r=1, so it does not encode halting of arbitrary machines.
