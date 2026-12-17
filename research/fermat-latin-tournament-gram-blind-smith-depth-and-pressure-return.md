# Tournament Latin sheets with identical Grams and different integral return depths

This combines the [transversal tournament refinement](https://github.com/eliottcassidy2000/math/commit/ba8f1aa01a1c906227b4c569f6c628ba8abb3659), [arithmetic hypergraph saturation](https://github.com/eliottcassidy2000/absolute-shtuka/commit/550f4379103980a08c08392c88f54a4c257cf6f1), and [actual isothermal loop generators](https://github.com/eliottcassidy2000/math/commit/9023bd46a188bbd2fcff25311589170f79705d70). It answers the braid/tensor thread with a joint counterexample, not a proposed identification of the two theories.

## The sheet presentation

Let G be a finite abelian group of size k and let D⊂G contain 0. Blow up a directed triangle into three transitive fibres A,B,C, labelling each by G. Mark cyclic triangles (A_i,B_j,C_(i+j+d)), d∈D. Write B_D for the integer vertex-by-triple incidence matrix (not the triangular boundary operator). Then

    coker B_D ≅ Z² ⊕ G/<D>.

Indeed change signs of the C generators to give a_i+b_j=c_(i+j+d). The two axes in the 0-sheet give c_0=a_0+b_0 and identify all three relative generators x_i. The rest of the 0-sheet gives exactly x_(i+j)=x_i+x_j. Each additional triangle in the d-sheet now gives x_d=0, regardless of its coordinates. These are reversible presentation eliminations. In the cyclic case, the axes and the non-axis cells of row i=1 already supply all zero-sheet relations in exactly 3k−2 columns, its rational rank. The wraparound relation in that row is kx_1=0. Each extra shift requires only one representative column to impose its relation; no need to read a whole extra sheet.

The entire incidence Gram depends only on k and |D|: diagonal k|D|, cross-fibre |D|, otherwise zero. In particular on 24 vertices use G=Z/8 and D={0,2} vs {0,4}. Each has 128 marked triangles, rank 22 in characteristic zero and odd characteristic, rank 21 mod 2. The integral saturation quotients are Z/2 and Z/4. For N≥1 the modular kernel has cardinality 2^[106N+min(N,v₂(gcd(8,d)))], so mod 4 is the first separation.

The first difference can be delayed arbitrarily, including at odd primes: take k=p^(a+2) and shifts p^a and p^(a+1) for a≥1. Their common field ranks and incidence Gram do not control when the first distinguishing read appears, namely mod p^(a+1).

## One common tournament and all three flattening Grams

For a single sheet, each one-leg flattening of the indicator tensor has Gram kI: at each pair of labels on the other legs exactly one label occurs. Hence every abelian group of a fixed order gives all the same flattening Grams, pair marginals, and incidence Gram on the same labelled tournament. Field ranks additionally depend only on the p-ranks of G. For example on 48 vertices, G=Z/8⊕Z/2 and G'=Z/4⊕Z/4 give the same ranks over every field (46 away from characteristic 2, 44 at 2), and even the same saturation *index* 16. The two groups contribute 8 and 16 extra kernel choices mod 4. Thus neither all tensor singular values, all field ranks, nor all of those plus the total index determine the first unequal prime-power read. Independent integer unit-pivot elimination verifies the 24-vertex pair has 21 unit factors and remaining gcds 2 and 4; the 48-vertex pair has 44 unit factors, remaining entry gcds 2 and 4, and both remaining 2-minor gcds 16.

More generally a p-primary type with exponents e_i contributes p^(sum min(e_i,N)) beyond the free-kernel factor at level N. Successive differences of these normalized logarithms count e_i≥N; all prime-power sizes reconstruct the full type. The field test is the first difference only. The construction realizes this entire ambiguity for abelian groups of fixed order and fixed p-ranks with no change in the tournament or the listed Grams.

## The exact pressure seam

The archived Neményi net realizes two actual continuation loops in a single named rational pressure frame, S=diag(k+1,1) and U=I+E₂₁. In that frame H_d=S U^d has H_d−I with sole nonzero column (k,d). Its torsion cokernel is Z/gcd(k,d), exactly the saturation quotient of the two cyclic sheets. The whole cokernels differ by a free rank-one summand. For k=8, d=2 vs 4, both H_d have scale 9 and H_d⁻¹ E₂₁ H_d=9 E₂₁. Thus the marked conjugation clock of U is identical; the integral fixed-point equation distinguishes the two depths. In the chosen frame, removing the shear uses d/k, with denominator 4 vs 2. Mod 2 both fixed-point tests see zero in that column; mod 4 only the d=4 column is zero.

The four ordered factors S,U,U,U^(d−2) give the same product in all five Mac Lane bracketings. For each sheet, the ternary constraint is an operation (i,j)↦i+j+d. Four inputs can similarly be rebracketed with a fixed shift assigned to each of the three original gaps: each bracketing adds each retained shift exactly once. Neither coherence statement forces equality of the integral fixed-point channels. The rational pressure frame comes from the real analytic continuation, but the choice of integral lattice in it is explicit, not claimed canonical. The higher-rank tensor examples do not assert a single two-dimensional pressure plane realizes their torsion.

For comparison: [the previous period chamber law](https://github.com/eliottcassidy2000/math/commit/3a07bb633cf2f6443b2fcd45c98ee747609c9d14) concerns real sign feasibility; [anchored splitting](https://github.com/eliottcassidy2000/abstract-structures/commit/139179747c2dc6505f6d7b5de8d77ad579f72153) retains the shear modulo the scale defect; [the Sylow-line Gram warning](https://github.com/eliottcassidy2000/math/commit/a7c06abcf98e2a971c8ea26bcfaf52d47bd755d2) separately distinguishes pair information from higher incidence. This is a finite marked-frame result, not a construction of an absolute shtuka.
