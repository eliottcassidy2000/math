# The 84-contact deep-hole shell contains an intrinsic six-name simplex

The [deep-hole stabilizer](hadamard-cross-polytope-deep-hole-five-rung-tower.md) and the [five-cube slab](euler-five-cube-slab-petersen-two-graph-and-tower.md) have the same ordinary tower. Here is an explicit map between their marked geometries, not just a shared initial group.

In the six-dimensional shell, the 72 integer contacts are ±2e_i and ±e_i±e_j; the 12 quarter-integral contacts are ±t_i, with t_i=(1/4)1−e_i. To verify the latter, a shortest point in either quarter-integral coset must have exactly one component of magnitude 3/4 and all others 1/4: choosing all coordinates of smallest magnitude violates the integer parity condition. There is one such choice for each position of the large component in each of the two cosets. The t_i have mutual Euclidean product −1/8, squared norm 7/8, and sum (1/2)1. Thus among the twelve quarter contacts the graph of inner product −1/8 consists of two disjoint K6s. The shell determines the two six-name shores without naming the ambient coordinates; either shore may be chosen. Their common center lines are opposite, and centering either shore gives a regular 5-simplex.

Take one shore, center it, and sum three different vertices:
```
t_i − (1/12)1 = (1/6)1−e_i,
Σ_(i in X) (t_i−(1/12)1) = (1/2)1−1_X     (|X|=3).
```
These twenty points are a translate and reflection of the vertices of Δ(3,6). Complement is opposition. Forgetting which shore was selected does not change the embedded vertex set. The action of the shell's S6×C2 on these vertices is exactly the affine slab action: coordinate permutation plus complement. Accordingly the induced action on ten opposition pairs is S6.

Marking a single quarter-contact pair ±t_i is exactly marking the hidden sixth coordinate. On choosing a representative through that label, intersection signs split pair comparisons into Petersen and its Johnson complement. Forget this pair but keep the sign product around each triangle and the exceptional S6 register remains. This tells us how the two K6 shores, the cubic six-coordinate geometry, and the ten-point opposition diagram fit together. It identifies neither the additive lattice automorphism group nor the unrestricted translative kissing problem.
