# Eisenstein Farey triangles: exact norm gluing and descent

[Hardy's Gaussian area test](https://github.com/eliottcassidy2000/abstract-structures/blob/078b33e1862c40fccaf4f055cb854fefd151a270/abstract-concepts/hardy-farey-gaussian-length-triangle-gluing.md) has a companion for the [hexagonal norm dictionary](https://github.com/eliottcassidy2000/math/blob/97bdb03e3aab2819192d8379677b293619669bc3/research/first-25-farey-reflection-and-square-sum-seams.md). For Q(a,b)=a²+ab+b², three positive integers A,B,C appear as Q-labels on ONE Farey triangle of primitive rays iff

    2(AB+BC+CA)−A²−B²−C² = 3.

In addition this equation has a canonical height-decreasing move on unordered triples. Every triple except (1,1,1) descends strictly by replacing its largest C with 2(A+B)−C and reordering. Thus all solutions grow from the single smallest triangle by the three Vieta mutations and permutation. This tests simultaneous gluing, not merely whether each pair of numbers can occur separately.

Proof. Adjacent primitive columns u,v have determinant ±1; the third ray is u+v or u−v. For M=(C−A−B), the integral binary Gram form is Ax²+Mxy+By² and its discriminant is M²−4AB=−3. Conversely that identity gives a positive definite integral binary form of discriminant −3. Choose a shortest nonzero lattice vector, necessarily primitive, extend it to a unimodular basis, and replace the second vector by an integral translate along the first until |M'|≤A'. In this basis B'≥A', so 3=4A'B'−M'²≥3A'². Hence A'=1 and M' is odd, so M'=±1 and B'=1. The form is Q up to the basis and a sign change. Pull the original marked basis back through that change: u,v and u+v are primitive and have exactly the given norms.

For descent, sort 1≤A≤B≤C. The two possible third inputs are A+B±sqrt(4AB−3). The lower is strictly below B unless A=B=1, because 4AB−3>A² except in that case. For a non-base solution the largest is therefore the upper root (including C=3 when A=B=1). The replacement is a smaller positive integer since the product of the roots is (A−B)²+3. The descent can stop only at (1,1,1). At the level of the marked Farey chart it is exactly the opposite-face mutation u+v ↔ u−v. This is a self-certifying integer descent independent of Collatz; what makes the proof possible is the fixed quadratic invariant that supplies the only candidate for the descending move.

The unordered triples with all entries through 25 are
     
    (1,1,1), (1,1,3), (1,3,7), (1,7,13), (3,7,19), (1,13,21).

This list follows by reversing the descent: the first successors past those three final branches have largest entries ≥27. More explicitly (3,7,19) has new alternatives 37 and 49; (1,13,21) has 31 and 67; (1,7,13) branches to (1,13,21) and (7,13,39). All comparisons are within the same two-ray frame.
