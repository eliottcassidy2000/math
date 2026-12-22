# Poveda decoder transfer: exact exterior conductor for free odd-order actions throughout the degree ladder

2026-12-22. Inspired by Alejandro Poveda, [The Failure of the Ultimate-L Conjecture](https://alejandropovedaruzafa.com/wp-content/uploads/2026/12/Arxiv.pdf), Lemmas 2.6, 2.12, 2.17. The paper's local end-extension and covering lemmas are not enough to identify the bounded target: a separate proof constructs a surjective factor map, with genuinely different decoding in the full and countable towers. This finite algebraic extension is independent of the paper's large-cardinal assumptions and is not an independent verification of its set-theoretic conclusion.

Extend [Littlewood's full-S_n conductor theorem](https://github.com/eliottcassidy2000/math/commit/55a14b8cbe007082c07f9f3652e962e088972662), Parmenides's coprime-degree transitive trace argument, and Littlewood's actual vertex-orbit statistic. The new point is the EXACT INDIVIDUAL DEGREE conductor for free actions, including all non-coprime degrees where the orbit trace alone is insufficient.

## Statement

Let R be any commutative ring with identity, G a finite group of odd order q acting freely on a nonempty finite vertex set X, |X|=mq. Put V=R^X, ε(e_x)=1, C_k=Λ^k V, ∂=contraction by ε, Z_k=ker ∂. For 1≤k<|X| let I_k(G,X;R) consist of scalars c for which there is a G-equivariant R-linear map P:C_k→Z_k with P|Z_k=c id. Then

 **I_k(G,X;R) = (q/gcd(q,k)) R.**

In particular for q|k there is an integral equivariant section (not merely a rational or modular one), although the degree-one conductor is q. The whole exterior complex admits ordinary marked-root contraction without any scalar; this exact conductor measures the additional symmetry-preservation requirement. Actual tournament automorphism groups have odd order, and any Cayley tournament has a designated regular translation subgroup, so this directly applies to those marked symmetries. We do NOT claim that the full automorphism group of every Cayley tournament acts freely.

A second result for the actual full tournament stabilizer, regardless of freeness: if d is the gcd of its vertex-orbit sizes, its INDIVIDUAL degree-two conductor is exactly dR, not merely the common all-degree conductor. Proof below.

## 1. Main constructive lemma: split at multiples of the group order

We prove by induction on q, uniformly in m and R, that I_k contains 1 whenever q|k, including the trivial endpoint cases k=0 and k=|X| (Z_0=R, Z_top=0 for nonempty V). The case q=1 follows by wedging one vertex.

Pick one regular orbit as V0=R[G]. By subtracting the basis of that orbit equivariantly from each other copy, split

 V = V0 ⊕ W,   W ≅ R[G]^(m−1),   ε|W=0.

Explicitly w_(r,g)=e_(r,g)−e_(0,g). This triangular basis change is integral and invertible. The exterior chain decomposes as a direct sum of

 Λ^l V0 ⊗ Λ^(k−l) W,

and its differential is only the V0 differential. The cycles in that summand are Z_l(V0)⊗Λ^(k−l)W, since the latter factor is free as an R-module.

On the indicated wedge basis of Λ^(k−l) W, G acts by signed permutations of subsets. For any subset A, its stabilizer H has odd order and therefore its sign on A is +1 (sign is a homomorphism to a group of order 2). Choose one oriented wedge per orbit and transport it coherently. This identifies that orbit's module with R[G/H], with no division by |H| or q.

The corresponding tensor summand, with its boundary, is

 Λ^l V0 ⊗ R[G/H] ≅ Ind_H^G(Res_H^G Λ^l V0),

with diagonal action. For instance g⊗u in the induced module maps to gu⊗gH; its inverse on u⊗gH is g⊗g^(-1)u. The construction commutes with the exterior differential.

Because H acts freely on the individual W basis vectors, H-invariance of A makes |H| divide k−l. Since q divides k, |H| divides l. If H is proper, it acts freely on the V0 basis (q/|H| regular orbits), so the induction hypothesis gives a genuine H-equivariant retraction onto the cycles at degree l. Induction to G gives a genuine section on this tensor summand. If H=G, q divides l, hence l is either 0 or q. At degree zero the projection is the identity, at degree q the cycle space is zero; both have the canonical scalar-one map. Take the direct sum over all l and all W-subset orbits. This completes the construction using only integral changes of basis, induction and componentwise maps.

## 2. Lower bound for p-groups, all degrees and any number of regular orbits

Let q=p^a. If q|k the lower bound is trivial. Otherwise write k=tq+r with 1≤r<q, 0≤t≤m−1. Use the same V0⊕W decomposition. Choose the wedge of all basis vectors in any t complete W orbits. It spans a trivial G-module direct summand of Λ^(tq) W: the subset is invariant, the sign action is trivial, and all other subset orbits form an invariant complement. Hence Λ^r V0 appears as a G-equivariant direct summand of C_k with its cycle subspace equally split.

If P is a c-retraction for C_k, restricting and projecting to this summand yields a c-retraction for Λ^r R[G] (on Z_r this is exactly c times the identity). Now any orbit of r-subsets of the single regular orbit G has cardinal q/|H| with |H| dividing r, because its stabilizer acts freely on that subset. Therefore its orbit size is divisible by d=q/gcd(q,r)=q/gcd(q,k). Equivariant endomorphisms have constant diagonal entries along signed basis orbits, so

 tr(P_r) ∈ dR.

As an ordinary R-module the cycles are a direct summand of rank binom(q−1,r); P_r has image there and acts as c on it. Thus tr(P_r)=c binom(q−1,r). Since q=p^a, the binomial is prime to p (all base-p digits of q−1 are p−1). A Bezout identity with d therefore implies c∈dR, over ANY R, even torsion rings. This argument concerns the actual individual degree, not just simultaneous retractions at all degrees.

## 3. Upper bound and general odd group

For each prime p^a exactly dividing q, a Sylow subgroup has a subgroup H of order h=p^min(a,v_p(k)) (finite p-groups have subgroups of every intermediate prime-power order). H acts freely on X and h divides k, so the constructive lemma gives an H-equivariant retraction P_H with scalar 1 at degree k.

Transfer by summing g P_H g^(-1) over left cosets G/H. It is well-defined and G-equivariant, maps into the same cycle subspace, and restricts there to [G:H] times the identity. Thus every scalar (q/h)R is attainable. The integer gcd of these coset indices over p is q/gcd(q,k); take an integral Bezout combination of the transferred maps to attain that exact scalar.

For the reverse inclusion restrict a G-equivariant map to the free action of each Sylow p-subgroup. The p-group lower bound says c∈p^(a−min(a,v_p(k))) R; these ideals for different primes are pairwise comaximal, and their intersection is their product. Hence c lies in (q/gcd(q,k))R. QED.

## 4. Arbitrary actual tournament stabilizer, edge/score degree

Let G be any permutation group on n vertices and d=gcd of the vertex-orbit sizes. If d is odd, any orbit of unordered vertex pairs has size divisible by d. Indeed for pairs within one orbit, count endpoint incidences: its cardinal times two is divisible by that vertex-orbit size; for pairs across two orbits, count one endpoint per pair. Since d is odd, division by 2 is harmless for this divisibility statement (no division in R is needed). In degree two the diagonal trace of any equivariant c-retraction is c binom(n−1,2), divisible in R by d. Because d divides n and d is odd, binom(n−1,2)≡1 mod d. Thus c∈dR. Conversely a linear combination of invariant orbit sums has augmentation d by integer Bezout, so contracting its wedge attains d (in fact all degrees).

Every tournament automorphism group has odd order: any nontrivial involution swaps some two vertices and would reverse their arc. Hence every vertex orbit has odd size. This proves that actual tournament degree-two conductor is exactly d, and the dyadic obstruction in full-S_n is never an actual stabilizer obstruction. It distinguishes the score/circulation split of integer arc perturbations from the separate question of sign-only tournament realizations.

## 5. Examples and exact distinctions

- Two disjoint directed triangles with all cross arcs in one direction: full stabilizer C3×C3, vertex orbits 3+3. The marked *diagonal* C3 acts freely on six vertices. Its degree-three decoder is integrally split (conductor 1), while edge-degree and degree-four conductors are 3. Do not infer the full-group degree-three conductor from the marked subgroup.
- Free C9 on 9 vertices: individual conductors by degrees 1...8 are 9,9,3,9,9,3,9,9. This is the exact non-coprime-degree improvement from the previous coprime trace theorem.
- Free C27 or the Heisenberg group of order 27: degree 3 costs 9, degree 9 costs 3, degree 27 on two or more regular orbits costs 1. Despite radically different subgroup incidence, the scalar conductor for these free actions agrees. It therefore cannot itself distinguish their prime Cayley tournament counts.
- Free order 125: degrees 5,25,125 have conductors 25,5,1 (last degree nontrivial when multiple regular orbits). The same p-adic ladder explains the difference between 27 and 125 at our tetrahedral/octagonal comparison scales, rather than identifying 3 and 5 numerically.
- For an order-q free action, marking a vertex selects an actual root and repairs all degrees at scalar 1. Keeping the displayed subset degree can also repair a particular unmarked degree (q|k), but not generally the entire chain. This is a precise distinction between a family of local sections, an actual degree-compatible section, and a common scalar conductor.

## Three source-first archive mechanisms

- [March tournament tetrahedron Tiling/Class/H/Aut](https://github.com/eliottcassidy2000/math/commit/0979d968b6d52186e71f026113b8e97042bd8894) keeps stabilizer constraint separate from the unmarked node and scalar path count. The present theorem separates its actual internal action from full relabeling, and reads its exact conductor for a prescribed degree.
- [M3c integral score/circulation obstruction](https://github.com/eliottcassidy2000/math/commit/6db8fc4fa0ed9e3cb36adf1712f0da315bca4b32) computes the complete-mesh obstruction (Z/n)^(n−2) for the more restrictive gradient-plus-circulation comparison. The stabilizer-equivariant section here need not choose that canonical gradient; this explains why its conductor can be an odd proper divisor of n even though the canonical mesh denominator remains n.
- [October modular loops / Busy Beaver size dictionary](https://github.com/eliottcassidy2000/math/commit/6ca2607f0a849bd3a78a2669a401e68725b2ac81) distinguishes resource size of a description from what a solver can recover; the present induction computes a genuine compatible end-extension map rather than merely asserting equal marginal ranks. More directly [Paley and Cayley-Dickson marked odd-cycle audit](https://github.com/eliottcassidy2000/math/commit/c98a09856ad38a6940b364c0668f0d8d05b3086b) motivates testing orders 27 and 43 with the degree-specific stabilizer marks (that older note was pre-registration, not a finished count).

These are finite arithmetic and group-action mechanisms, not a proof of the full absolute-shtuka object, an arithmetic conjecture, or the Ultimate-L argument. The next generalization is a nonfree action: determine individual-degree conductors from actual subset-stabilizer orbits and restriction-transfer, with mixed orbit sizes (e.g. full stabilizers of Cayley and ordinal-sum boards).


## Signed-orbit addendum: arbitrary finite free groups, including even order

Riemann independently obtained the subgroup induction and regular prime-power formula. The same proof actually removes the odd-order hypothesis if one retains the signs rather than suppressing them: a stabilized wedge line can carry its sign character χ:H→{±1}; its orbit module is Ind_H^G R_χ. The tensor/induction isomorphism in §1 becomes Ind_H^G(Res_H C_l(V0) ⊗ R_χ), and twisting an H-equivariant splitting by χ preserves it. In §2 the wedge of t whole W orbits is a direct summand carrying some one-dimensional sign character χ of G. The scalar retraction on Λ^r V0 ⊗ R_χ untwists by χ^{-1}; hence the identical trace lower bound works. Transfer and the Sylow argument in §3 do not use oddness. Thus I_k(G,X;R)=(|G|/gcd(|G|,k))R for EVERY finite group acting freely and every commutative ring with identity, with signs explicitly retained. For an even-order group this is a statement about a signed exterior module, not a tournament automorphism action. The odd-divisor degree-two result for actual tournament stabilizers is unchanged.
