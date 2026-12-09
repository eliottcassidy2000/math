# Three ternary circles on 27 sites: a rigid metric chart and its nine-color shear

**2026-12-09.** A simultaneous Moore, Pollock and Fermat session. This note establishes the shared metric/Collatz comparison. It builds a planar induced \(K_3^{\square3}\) using the Pythagorean rotations of denominators 5 and 13, classifies its three-colorings, and proves that closing the same named axis relations under the Paley-style Frobenius changes the chromatic number from 3 to 9. The third view cannot be added as more planar unit edges. The conditional or bounded advances in the three conjecture lanes are recorded in [the parallel conjecture notes](PARALLEL.md).

Inputs: [the earlier cubic 27-point box](../pythagorean_27_recurrence_crossover_brouwer_moore_transport_20261209.md), [Paley and Hoffman–Singleton comparisons](../paley27_moore_pollock_transport_20261209/README.md), [the Pythagorean 65 and Petersen sheet split](../second_orientation_petersen_65_20261209/README.md), [the lost central height](../ternary_walk_central_carry_20261209/README.md), and [adaptive arithmetic landmarks](../adaptive_determinant_arithmetic_atlas_20261209.md). [Exact replay](replay.cjs).

## 1. A 27-point planar realization with three closed ternary directions

The cubic box used three paths. Here replace each path by a unit equilateral triangle, retaining its cyclic direction. With \(\omega=(1+i\sqrt3)/2\), \(v_0=0,v_1=1,v_2=\omega\), take
\[
 \zeta_1=1,\quad
 \zeta_2=\frac{2+i}{2-i}=\frac{3+4i}{5},\quad
 \zeta_3=\frac{3+2i}{3-2i}=\frac{5+12i}{13},\qquad
 P(x)=\sum_{j=1}^3 \zeta_j v_{x_j}\quad(x\in\mathbb F_3^3).
\]
Changing one coordinate gives unit distance. The coordinates carry the actual \(3,4,5\) and \(5,12,13\) directions used in the arithmetic chart surrounding \(65=5\cdot13\); the choices of two distinct denominators force separation. In \(\mathbb Q(i,\sqrt3)\), multiply an alleged collision by \((2-i)(3-2i)\). Reduction at any prime above \(2-i\) forces the second coordinate's triangle difference to vanish: all other terms vanish, its coefficient is a unit, and a nonzero triangle difference is an algebraic-integer unit. Likewise the prime above \(3-2i\) forces the third difference to vanish, leaving the first. This is also checked on a common denominator of 130 in the replay.

**Rigidity.** In any injective planar unit-distance realization of \(K_3^{\square d}\), a Cartesian four-cycle is a rhombus: two opposite vertices have two distinct common intersections of their unit circles, which are symmetric about their midpoint. Its opposite-side differences agree. Apply this to every pair of coordinate directions: all triangle differences in one coordinate are independent of the other coordinates. Consequently every such embedding has additive separated-coordinate form, up to translation and separate choices of the equilateral triangles. In particular, for \(d\le3\) there can be no additional unit-distance edge between chart vertices:

* At Hamming distance two, if two unit contributions sum to a unit, they make angle \(120^\circ\). Their equilateral edge-direction sets agree up to sign. There then exist two different-coordinate changes with opposite unit increments, contradicting injectivity.
* At distance three, if three unit contributions sum to a unit, there is an opposite pair among those three. Indeed, in a zero sum of four planar unit vectors, either the first pair is opposite or the unordered pair with that nonzero sum is unique (intersection of two unit circles); pairing with the negatives of the other two gives antipodal pairing. Opposite increments from two coordinates again contradict injectivity.

So the displayed 27 points induce precisely the 81 edges of \(K_3^{\square3}\). The obstruction is stronger than failure of this *particular* choice of angles: no injective planar embedding of this full 27-vertex port system can turn a missing pair into a direct unit edge.

Every labeled 3-coloring is \(c_0+\epsilon_1 x_1+\epsilon_2 x_2+\epsilon_3 x_3\), \(\epsilon_j=\pm1\) over \(\mathbb F_3\). Each axis line uses all three colors, and a permutation of \(\mathbb F_3\) is affine. The unique polynomial with coordinate degrees at most 2 is therefore multi-affine; for each \(i\) its \(x_i\) slope can never vanish. This slope is affine in any other coordinate with the rest fixed, so it is constant in each other coordinate. There are exactly 24 labeled colorings and four after quotienting by relabelings. The three directions alone cannot prove a five- or six-color conclusion, but the four color patterns form a small exact boundary record for testing an external gadget.

## 2. Same 27 addresses: adding a third comparison view forces nine colors

Center the unhalved \(3n+1\) update at its fixed residue \(13\bmod27\). Then it is multiplication by 3, which is exactly the nilpotent shift \(L(a,b,c)=(0,a,b)\) in ternary digit order. The [Paley basis](../paley27_moore_pollock_transport_20261209/README.md) identifies \(S=1+L\) with Frobenius on the additive group of \(\mathbb F_{27}\). This is a statement about a finite affine packet, not permission to run three odd Collatz steps without parity guards.

Let \(G\) be the Cartesian triangle graph on these addresses. Two views \(G\cup S(G)\) still admit \(x_1+x_2+x_3\) as a proper 3-coloring, since every additional direction is \(e_1+e_2\) or \(e_2+e_3\). Include the third view \(S^2(G)\), and the set of directions is
\[
 e_3;\quad e_2,\ e_2+e_3,\ e_2-e_3;\quad
 e_1,\ e_1+e_2,\ e_1-e_2+e_3 .
\]
The first four are all the projective directions in each slice \(x_1=\text{constant}\), so each slice is \(K_9\). The coloring \((x_2,x_3+x_1)\) is proper for all seven directions, proving chromatic number exactly **9**. The 27-vertex set and two of the comparison views were compatible with three colors; keeping all three creates a local clique obstruction. This does not say Frobenius stops acting on the Paley tournament. It says it cannot be implemented by closing the same planar unit-distance chart under its translates: the newly required Hamming-distance-two and -three edges are prohibited by the planar rigidity theorem above. The underlying Moore comparison may keep these edges as marked correspondences, but cannot inherit their metric interpretation automatically.

This is a finite barrier **before** invoking a large certificate bound. [Glazer's TREE(3) release](https://github.com/elliotglazer/hadwiger-nelson-tree3/) distinguishes its paper argument, conditional formal extraction bridge, and still-open closed machine-checked gate. That bound concerns the size of a genuine unit-distance witness, not the depth-three ternary coordinate tree here. In the present chart, all direct additional metric constraints on the same points fail; the next coloring experiment would have to use auxiliary vertices or change the geometric chart. No general plane chromatic-number, Moore degree-57, Pollock, Fermat, or Collatz conjecture is concluded from these 27 states.

A corollary is that **at most three full affine directions** of \(\mathbb F_3^3\) can be realized as planar unit edges by any injective placement with all their translates. Choose a basis among the candidate directions and restrict to its span. Its Cartesian products of triangles have the rigidity just proved (if the basis has size two, the two-coordinate argument already suffices). Any extra direction is a combination of at least two basis axes and hence requires a prohibited edge. The explicit chart attains three directions; of the 117 affine lines in this ternary space that is exactly 27 complete line triangles. The count does not bound arbitrary partial affine-line systems with none of those complete axes.

