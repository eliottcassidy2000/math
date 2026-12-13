# The reflection quotient of the refinement sphere has 2-torsion

Fix the n-vertex marked spine and let X be the order complex of intermediate component refinements, removing the two extremal partitions. Let T be spine reversal, F=X^T the fixed complex, and Y=X/T the orbit space. **F and Y are different**: F keeps only symmetric partitions; Y identifies every partition with its reflected partner. Neither is the physical complement-line graph.

Use the [full interval sphere calculation](https://github.com/eliottcassidy2000/math/blob/d6cb37349d66e59db5942c44cffcb9c55d4da1fd/research/tournament_refinement_intervals_homotopy_and_path_dual_20261213.md) and the [blue fixed-locus calculation](https://github.com/eliottcassidy2000/math/blob/e667eadf350c7919700fe850d7593488189f218b/research/fermat_blue_reflection_fixed_refinement_homotopy_20261213.md). For n≥6 in the spherical cases, X≃S^d and F≃S^f, where (d,f)=(2k−3,k−2) at n=3k and (2k−2,k−2) at n=3k+1.

**Result.** Put r=d−f. The reduced integral homology of Y consists of:
- one copy of Z/2 in each of degrees f+2, f+4, … strictly below d;
- one Z in degree d if r is even, and no top group if r is odd;
- zero otherwise.

For n≡2 (mod 3), Y is integrally acyclic. For example at n=9 the quotient has the homology of S³, whereas at n=10 its only nonzero reduced integral group is H₃=Z/2. No homeomorphism or homotopy equivalence of the quotient is asserted.

## Proof

Reflection preserves the refinement order. An invariant simplex is a chain left setwise fixed, so every vertex on it is individually fixed. Thus all relative cells of (X,F) are free pairs, without orientation inversions. In characteristic two, summing lifts and projecting give a short exact sequence of relative cellular chain complexes

0 → C_*(Y,F;F₂) → C_*(X,F;F₂) → C_*(Y,F;F₂) → 0.

At the integral level, the projection admits a transfer in the other direction on **absolute** chains whose composite with projection is multiplication by two: sum both lifts on a free orbit, and take twice the fixed lift on a fixed orbit. The boundary formula holds because a fixed facet of a free cell appears twice in the sum. Consequently any positive or reduced degree group of Y where X has zero integral homology is killed by two. Over Q the quotient chains are the coinvariants of the X chains, which is an exact functor for a finite group over Q.

Let A_i=H_i(Y,F;F₂) and B_i=H_i(X,F;F₂). If f+1<d, B_i has one generator each in degrees f+1 and d and vanishes otherwise. The long exact sequence gives A_i=0 below f+1 and above d by induction from the nonzero finite range. It then gives A_d=F₂, since A_d injects into B_d and the alternative A_d=0 would force B_d=0. The successive connecting maps give one copy of F₂ in every degree down to f+1: at the last step there is an injection from the group above and a surjection from B_(f+1). When f+1=d, B_d has dimension two and the same exact sequence reads 0→A_d→B_d→A_d→0. In either case the projection B_(f+1)→A_(f+1) is surjective. The boundary from B_(f+1) to reduced H_f(F) is surjective, so by naturality the quotient pair's boundary A_(f+1)→reduced H_f(F) is an isomorphism. It follows that the absolute **reduced mod-two quotient homology** is exactly one generator in each degree f+2 through d.

The alternating chain trace of T on reduced chains counts only fixed simplices. It equals the reduced Euler characteristic of F, namely (−1)^f. Thus the reflection action on the integral top class of X is (−1)^(d−f). This gives the claimed rational rank of the quotient. The mod-two Betti numbers, universal coefficient theorem, and the fact that torsion is killed by two now force the integral list by induction: starting at f+2, a new Z/2 supplies one mod-two class in its degree and one in the next; at d the free rank is one precisely when the previous degree supplied no torsion and d−f is even. To rule out higher-order 2-torsion in degree d itself, the absolute transfer sends torsion into the torsion-free H_d(X), so all such torsion is killed by two as well. When X and F are contractible the relative short exact sequence gives zero quotient relative homology mod two and hence zero reduced quotient homology mod two; the same transfer gives integral acyclicity.

**Model check.** These groups match those of S^f * RP^(r−1), the orbit space of a linear involution on S^d that negates r coordinates. Thus the 2-torsion is not visible from the Euler count of either sphere alone. Whether this refinement quotient is equivalent to that join, or whether a more refined invariant splits them, is a separate problem.
