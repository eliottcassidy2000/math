# Two isogenous split cubics and an exact self-converse five-slot detector

**Proved.** In Paley(31), mark either {0,1,6} or {0,1,17}; put B into the three marked slots and A into the others. If equal-order A,B first differ at directed motif size d, the outputs agree through 3d+1, and first differ at 3d+2 in both ordinary and strong directed motifs. If there is a self-converse witness at the input's first differing size, the output has one too. Hence the sharp threshold also holds after identifying motifs with their converses, and this last assertion can be iterated. The split elliptic curves of the two markings have identical Frobenius polynomials and different j-invariants.

## Equal elliptic statistics

On F31 put x→y iff y−x is a nonzero square. Both marks are cyclic. For λ=6 and 17, the trace of the elliptic curve y²=x(x−1)(x−λ) is 4 by summing the quadratic character of the cubic. Thus the point count is 28, and the polynomial is T²−4T+31 in both cases. They have the same extension-field counts, and are isogenous over F31 by [Tate's finite-field theorem](https://pazuki.perso.math.cnrs.fr/index_fichiers/Tate66.pdf#page=6). The Legendre formula 256(1−λ+λ²)^3/[λ²(1−λ)²] gives j=0 versus j=28, so they are not geometrically isomorphic. The two-context tournament count below is strictly finer than their common zeta function; no claim about the full absolute-shtuka chart is implied.

For either marking the eight counts for the labeled outgoing-mask bits 0 through 7 are (3,4,4,3,4,3,3,4). This can be checked by direct quadratic character evaluation or via [Ramanujan's trace formula](ramanujan_paley_marked_triangle_frobenius_motif_amplifier_20261211.md). At primes 3,7,11,19,23 the normalized directed cyclic triangle orbits have distinct traces in each field: (0), (4,−4), (0), (0,−8,8), (4,−4), respectively. To replay the finite comparison, iterate λ with χ(λ)=−1, χ(λ−1)=1; identify λ under rotations with −1/(λ−1) and (λ−1)/λ. Thus 31 is the first prime Paley chart with an equal-trace pair in distinct affine square-map orbits.

## The five-slot count

For each marked vertex a, let b be its successor along the marked cycle. Seek two exterior vertices x,y: x sends only to a among the marks; y sends to exactly a,b; and y→x. The counts over each choice of a are
```
marks {0,1,6}:     a=0 gets 6; a=1 gets 6; a=6 gets 6.
marks {0,1,17}:    a=0 gets 7; a=1 gets 8; a=17 gets 5.
```
For example with a=0, the two sets of eligible x,y are respectively {3,11,15,26} and {13,22,24} for λ=6, or {6,11,21,26} and {22,24,27} for λ=17. There are 18 versus 20 copies of this marked quotient Q, counting unordered exterior pairs once because their outdegrees into the triple distinguish x from y.

Use indices 0,1,2 for marks and 3,4 for exterior vertices, with (a,b,x,y)=(2,1,3,4). The arrows of Q are
```
1→0  0→2  0→3  0→4  2→1  1→3  4→1  3→2  4→2  4→3.
```
The permutation (0 2)(3 4) reverses every arc and respects the 3+2 sort. The quotient is strongly connected and prime (no module of size 2, 3 or 4). The small check is reproducible: for each subset S of such size, test whether an outside vertex has both an outgoing and an incoming arc to S; all 25 subsets pass. Strong connectivity also follows from the spanning directed cycle 0→4→3→2→1→0.

## Why the leading coefficient cannot disappear

Let m=|A|=|B| and let L be the degree-d leading part of the signed induced-deck difference. The transitive vertex and arc actions of the affine group cancel terms using zero, one or two copies of the child difference. Terms with three such copies and no occupied exterior slot have identical cycle skeletons. Those with exactly one occupied exterior slot cancel by the identical labeled outgoing-mask profiles, regardless of internal size; this includes size two in that slot or a next-degree marked factor. Through degree 3d+1 there is nothing else. At 3d+2, the only remaining terms are L in all three marked slots and one singleton in each of two exterior slots.

Choose any d-vertex type F with coefficient c_F≠0 in L. Substituting F,F,F and two singletons into Q gives a strong motif. Its maximal proper modules are exactly the five original blocks: a module touching several blocks projects to a module of Q, so must touch all five; then it cannot omit any vertex, because every quotient vertex has both an in- and an out-neighbor. Every block of any alternative five-block representation must itself be a module and lie in a maximal one, so all five must agree. Since d≥3, the marks are recovered as the three nonsingleton blocks. The coefficient difference is exactly 2m²c_F³, in the order λ17 minus λ6. If F is self-converse, so is the whole motif, by the displayed permutation; merging converse types cannot cancel it.

For example use the two equal-score five-vertex seeds from the [seven-slot amplifier](fermat_paley7_twin_cycle_exact_motif_amplifier_20261211.md). Their first difference is at four and includes the self-converse strong four-vertex type. Iteration gives nested odd equal-score strong pairs with N_j=5·31^j and exact converse-folded threshold d_j=5·3^j−1. This is not an improvement on the delay exponent of the eleven-slot amplifier. [Nemenyi's distinct Paley(59) example](nemenyi_paley59_triangle_two_attachment_collision_amplifier_20261211.md) postpones even directed detection to three exterior vertices. Our contribution is the smaller equal-zeta example and an explicit self-converse detector which propagates through iteration.
