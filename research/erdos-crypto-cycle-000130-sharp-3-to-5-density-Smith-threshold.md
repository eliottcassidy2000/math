# 000130 — sharp 3→4→5 density thresholds for universal residue Smith rigidity

Cycle 197/223. Independent discrete arithmetic. The dense-hole incidence theorem of 129 had a sufficient density >3/4 for ternary and >2/3 for higher arity. A three-pair transport trick improves the latter at degree five. All three thresholds are sharp in the universal cyclic-group model, already at zero target.

Let A⊂Z/n and form the integer incidence matrix of all d-multisets from A with prescribed sum s. The universal coker formula of 129, Z/g × Z/(dn/g), g=gcd(d,n,s), holds at:
d=3: |A|/n>3/4;
d=4: |A|/n>2/3;
d≥5: |A|/n>1/2.
The first two are the proved difference-transport bounds from 129. We establish the third and exhibit sharp boundaries.

## Three-pair proof at degree five
Since |A|>n/2, A+A=Z/n and for every displacement g there is some pair x,x+g∈A. As in 129, D_g=e_(x+g)−e_x is independent of the choice of x, because any two equal-sum pairs can be completed by d−2 shared fillers (at least two fillers, whose sum can be anything).
For any g,h, take **three independently chosen pairs**
x,x+g; y,y+h; z,z+g+h, all in A.
The triples (x+g,y+h,z) and (x,y,z+g+h) have equal sums. At d≥5 there are d−3≥2 common fillers, so both triples can be completed to the target s without requiring a common physical triple intersection. Subtract the two incidence relations to get D_g+D_h=D_(g+h). Thus the entire displacement representation is additive. The rest of the proof in 129 shows every e_a=G₀+aD, nD=0, dG₀+sD=0; the obvious reverse map gives equality, not only a quotient. This is a literal degree-five repair of the missing common triple: three paired displacements plus two arbitrary filler units.

## Three exact sharp countermodels at the boundary
1. At d=3 take n a multiple of4 and allow residues {1,2,3} modulo4, density3/4, target0. Project onto the three residue generators. Subtract1 from labels: equivalently allowed {0,1,2}, target1 mod4. The only unordered zero-sum-target triples are (0,0,1),(1,2,2). Their integer incidence rank is2 in three rows, leaving a free direction. Every original multiset projects into these relations; the actual cokernel surjects on this infinite quotient. Hence the universal finite formula fails exactly at the 3/4 boundary.
2. At d=4 take n a multiple of3, allow residues {1,2} mod3, density2/3, target0. A four-tuple has sum4+j mod3, j=#2, so the only allowable j is2. Both residue multiplicities forced (2,2); quotient has free rank1 and torsion2. Again actual cokernel surjects onto it. Sharp at2/3.
3. At d≥5 take n even, A the even subgroup, density1/2, target0. This is the full cyclic incidence on Z/(n/2), so its coker has order d n/2 rather than d n. Apply the dense theorem to the reduced group with no holes (or n=2 as the one-generator degeneracy). This fails the universal conclusion at exactly1/2 despite having many valid tuples.

Thus these are sharp uniform density thresholds for arbitrary cyclic n and allowed A, not merely conservative sufficient bounds. Other patterns below the thresholds may still satisfy the universal Smith formula. This is a combinatorial shadow with repeated entries permitted; it does not assert the same threshold for the distinct-prime physical guard hypergraph.

## Roots
* [Uniform additive repair with dirty XOR reads](./dark-circle-dirty-survivors-uniform-additive-repair.md): the extra free units can repair a missing common location without assuming it exists.
* [Torsion seam three/five real-rational](./littlewood-crypto194-torsion-seam-three-five-real-rational.md): degree shifts can turn a local obstruction into a different integral seam; here the thresholds are exact coset counterexamples.
* [Additive seam fixed-window finite editing](./additive_seam_fixed_linear_window_finite_edit_theorem_20261213.md): comparing equal-sum tuples with a shared completion recovers the affine coordinate.
* Gauss's tetrahedral Newton repair and Hardy's generalized parity-grid resource ladder suggested testing the next arity rather than extrapolating the cubic density. The three→four→five transition is (3/4	o2/3	o1/2), with explicit witness and obstruction at each rung.
The original Andrica and other open targets remain unresolved; this is a reusable exact residue structure.
