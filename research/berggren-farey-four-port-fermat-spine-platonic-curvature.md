# The Berggren tetrahedral ports are a marked Farey quadrilateral

There are three distinct operations here. The Berggren tree has a literal four-port model; the 3→5 tiling-to-solid count is a curvature-and-duality operation; and the Fermat-prime question is a second-address problem on a named spine. Their marks can be compared without identifying the three claims. In particular the fixed solid is the **tetrahedron**; the cube and octahedron are dual.

## Contract one color of Farey sides

In the upper half-plane Farey triangulation, label a reduced projective rational n/m by its nonzero vector (n,m) mod 2. Every triangle has all three labels, since neighboring primitive vectors have determinant ±1. Call (1,0),(0,1) the first two colors. Exactly one side of each triangle joins them, so deleting those sides glues the triangles into ideal quadrilaterals; equivalently their dual edges form a perfect matching in the trivalent dual tree. Contracting the matching gives a four-regular tree. One quadrilateral is
```
Q = (0, 1/3, 1/2, 1),     deleted diagonal (0, 1/2).
```
Mark (0,1) as the parent port. The other three sides bound precisely the three child intervals. Their transformations are
```
L(t)=t/(1+2t),     M(t)=1/(2+t),     R(t)=1/(2−t).
```
Each preserves the chosen matching mod two: L fixes the colors and M,R exchange the first two, keeping the third fixed. It sends the marked port to the corresponding child side and Q across that side, because it sends (0,1) into the corresponding interval (0,1/3), (1/3,1/2), or (1/2,1) and takes geodesics to geodesics (use the reflected upper-half-plane lift for determinant −1). Therefore applying the three children recursively gives exactly the rooted component of the contracted dual tree. The first tile has a virtual parent outside its chosen component. Its four sides, or equivalently the four faces of a marked tetrahedron, are literal ports: one parent and three children, cyclically ordered by the planar chart. This is a combinatorial dual-tree statement, not a claim that an ideal quadrilateral is a Euclidean tetrahedron.

With t=n/m these are exactly the three primitive Pythagorean parameter maps:
```
(m,n) -> (m+2n,n), (2m+n,m), (2m−n,m).
```
The inverse on each open interval decreases the first positive parameter and preserves opposite parity and coprimality. The boundary 1/3 is inadmissible (both parameters odd); 1/2 is the root (3,4,5). This gives a direct uniqueness check without identifying different rooted charts.

The middle and right children have the **same binary parameter action** but their marked first coordinates differ by 2n. They agree through digit v₂(n)+1 and separate at the next digit in this fixed integer frame. Likewise the two stencils C+z+z⁻¹ at C=3 and C=5 agree mod two but have swapped cubic margins (v₂(C−1),v₂(C+1))=(1,2) and (2,1). These are two exact examples of a binary identification with a lost integral register; the arithmetic roles of n and C are not equated.

## The Fermat rungs sit on one exact spine

The left spine has t=1/M with M=2,4,6,…, since L increases M by two. For n≥1 the Fermat number F_n=2^(2^n)+1 is the hypotenuse at M=2^(2^(n−1)); from one Fermat rung to the next square M, or square t. The known prime rungs F_1,…,F_4 consequently sit at depths 0,1,7,127. The next rung F_5 is at depth 32,767. F_0=3 is not a primitive Pythagorean hypotenuse at all.

Each prime p dividing F_n has ord_p(2)=2^(n+1), hence p≡1 mod 4. In the Gaussian integers, every primitive representation of F_n as a sum of two squares chooses, for each p, its entire prime-power exponent on one of the two conjugate prime factors; mixing a factor and its conjugate would give a common rational divisor of the two legs. Units and the simultaneous conjugation identify the choices in pairs, giving exactly (2^{\omega(F_n)-1}) distinct primitive Pythagorean addresses. No F_n here can be a proper prime power: an even exponent would make 1+M² a square strictly between M² and (M+1)², and an odd exponent k>1 in p^k−1 produces the odd factor 1+p+…+p^(k−1)>1 of a power of two. Therefore the named spine address is unique iff F_n is prime. This turns the second-orientation idea into an exact criterion; it does **not** prove a sixth Fermat prime impossible.

## The literal plane-to-solid and Moore operations

For a regular map {p,q}, the Euclidean flatness tie is 1/p+1/q=1/2; the three ordered pairs are (3,6),(4,4),(6,3), namely triangle, square, hexagon faces. Duality exchanges the first and third and fixes the square tiling. In the spherical list, fix valence three and inspect (p,3): Euler gives V=4p/(6−p). The allowed p are 3,4,5, giving tetrahedron, cube, dodecahedron. The tetrahedron stays fixed under duality; cube splits with octahedron, dodecahedron with icosahedron. That is the literal 1+2 → 1+2+2 correspondence of duality packets. The boundary p=6 of the trivalent family is the hexagonal tiling; the spherical p=3 and p=5 are just face sizes, not a change in valence.

For the Moore comparison keep **radius two** fixed. The dodecahedral two-rail graph GP(10,2) has an index-plus-five free involution; quotienting gives GP(5,2), the Petersen graph. The outer rail undergoes C10→C5 under the very same quotient. This makes the embedding of the degree-two Moore pentagon inside the cubic Moore graph literal: the latter adds the inner step-two rail and corresponding spokes. There are no triangles or squares in GP(5,2), since a mixed short cycle would require matching a ±1 outer edge to a ±2 inner edge with two spokes. Its ten vertices saturate 1+3+6. More generally the degree-two diameter-r Moore graph is C_(2r+1). This is a graph operation distinct from the Euclidean/spherical curvature operation and from the odd-center lift.

Sources brought together: [Gaussian-square Farey adjacency](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/01-canon/theorems/THM-3333-gaussian-square-farey-pythagorean-triangular-light-cone.md), [the Petersen Frobenius-port tower](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/05-knowledge/results/riemann_petersen_frobenius_tower_critical_group_5primary_20261211.md), [the Fermat offset sieve and signed transport](https://github.com/eliottcassidy2000/math/blob/edce9d042782c1ee339fcec8bd79480e33591e1e/research/fermat-neighbor-sieve-primitive-norm-survivors-and-rung-transport.md), and [the 3/5 integral margin law](https://github.com/eliottcassidy2000/math/blob/80cfc3eec0ef8d9dbc3407bbab7efb90343b1b76/research/rule90-odd-center-weight-complete-binary-margin-law.md). The atlas already distinguishes root, valence, curvature and girth; the new point here is the named four-port quadrilateral and the exact Fermat spine coordinates.

## The harmonic half-turn is an actual integral Farey motion

This quadrilateral is exactly [Shannon's harmonic tetrad](https://github.com/eliottcassidy2000/math/blob/eb3436188b979259fe9e2ee2cbddb83ccff310ae/research/berggren-harmonic-tetrahedron-first-split-at-five-and-platonic-duality.md), not just the same number of ports. The change of coordinate
```
psi(t) = (3t−1)/(1−t)
```
sends its four vertices in cyclic order to −1,0,1,∞. Conjugating x↦−1/x back gives (t maps to (2t−1)/(5t−2)), whose matrix [[2,−1],[5,−2]] is integral of determinant one. It exchanges 0 with 1/2 and 1/3 with 1, and carries the parent port to the opposite port. It is therefore an actual symmetry of the Farey tile which is *broken* by choosing the parent; it is not an abstract permutation added after the fact.

The conjugating coordinate has determinant 2, so it is invertible at every odd p. The half-turn has the same two transpositions on the four marks mod 3 and mod 5. The rest is a separate axis read: fixed points satisfy x²=−1. There are none mod 3; mod 5 both ±2 lie outside the marks and exhaust their complement. Later Fermat primes also split this equation, but do not exhaust a complement of size p−3. This is the precise local 3→5 comparison behind the two extra directions; it says nothing about ruling out a later Fermat prime.
