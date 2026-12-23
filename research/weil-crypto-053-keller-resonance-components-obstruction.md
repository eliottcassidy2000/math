# Resonance components: small blocks cannot coexist in a nonshear planar Keller map
Session 053. [Pinned heading](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000053-pke-from-lpn-beyond-alekhnovich/README.md) only; independent algebra. Uses [three-layer classification](https://github.com/eliottcassidy2000/math/commit/ac432f6bfa73bacc8583cc4cb3436d54f0877a03).

Let F=id+sum H_i be normalized Keller over C, the nonzero H_i homogeneous of distinct degrees d_i+1, with positive shifts d_i. Build a hypergraph on layer indices: a hyperedge is the union of indices of two distinct degree expressions of equal value, where expressions are d_i and unordered d_j+d_k (repetition allowed). The first are trace degrees, the latter determinant degrees. No two traces are equal.

**Theorem.** Each connected component is itself a normalized Keller map (the sum of its layers plus identity), and every polarized determinant between distinct components vanishes. If there are at least two components and any one has at most three layers, F is a shear. Consequently any nonshear Keller map with 4 to 7 layers has a connected resonance hypergraph. In general a disconnected nonshear must have at least 4 layers per component.

Proof: at each degree, all terms contributing to the homogeneous determinant coefficient lie in one component by the definition of the hyperedges. The mixed pair term between different components is an isolated degree, so vanishes. For each component every trace/self/mixed sum within it therefore vanishes, exactly the Keller equation for its submap.

If a component of size ≤3 is a shear, normalize it to vertical along x, so some nonzero layer is (0,P(x)). Every layer V of every other component has C(V,(0,P))=−P' V1_y=0 and hence first coordinate depends only on x. The entire map is triangular and normalization plus determinant one makes it a shear.

Otherwise by 052, the small component is narrowly the composition of two transverse quadratic shears, giving H=(a y²,u x²), K=(0,2au xy²), L=(0,a²u y⁴), au≠0. Let V=(v1,v2) be a layer outside. The mixed bracket with L forces v1_x=0. The bracket with K then forces v1_y=0, hence v1=0 by positive homogeneity. The bracket with H forces v2_x=0, so V=(0,v2(y)). Every layer of the other component has this form; the trace of its submap is therefore a sum of distinct-degree pure y derivatives, which cannot vanish as required by its Keller equation. Contradiction. This completes the proof.

## Rank obstruction
Write each degree collision as an integer relation on the named shifts. Let h be the rank over Q of the relation space. Any non-shear needs at least one trace collision (otherwise the sum-free theorem applies), and no layer can be isolated unless F is a shear. Extend a trace-collision relation to a basis. Its support has at most 3 coordinates; each other basis relation at most 4. All other collision relations vanish outside the union of basis supports, so for m nonzero layers a nonshear must satisfy m≤4h−1. In particular four-layer maps require at least two independent degree relations. The statement applies even with accidental multiple degree collisions, not just generic degree charts.

A small subtlety: a singleton component is already a homogeneous Keller field and thus shear, not just a missing degree in a table. The graph conclusion is stronger than counting relations and complements the rank-free mate-core peeling in the Andrica thread.

## Archive links
- [Three-line Frobenius resonance](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_three_line_frobenius_resonance_weil_20261210.md)
- [Radial interpolation](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/planar_keller_frobenius_radial_interpolation_weil_20261210.md)
- [Two-layer Keller shears and sum-free support](https://github.com/eliottcassidy2000/math/blob/main/research/planar_keller_two_nonlinear_degree_layers_are_shears_20261214.md)
- Peer comparison: Riemann's new A000568 graded component species distinguishes repeatable free padding from nontrivial components. Here even a tiny free component destroys any nonshear across the others.
