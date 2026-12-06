# Circular tournament flags, moving centers, and Jacobian constraints

Continuation of [triangular storage and the Mittenpunkt norm](PLATONIC-MITTENPUNKT.md), [the midpoint hinges](MEDIAN-HINGES-WHEEL.md), and [the Pollock disk transfer](README.md). Three things should not be identified: an encoding of an arbitrary tournament, a tournament induced by one geometric center, and a census of the lattice points on which a graph encoding is supported.

## 1. Turn triangular storage into signed annuli without losing the spine

Put the labeled vertices at z_j=exp(2πij/n) on the unit circle. For the directed edge i->j, place one flag at
\[
q_{i\to j}={z_i+z_j\over2}+\varepsilon{z_j-z_i\over2},\qquad 0<\varepsilon<1.
\]
Write m=(z_i+z_j)/2 and d=(z_j-z_i)/2. The two directions select m±εd. The equations m·d=0 and |m|²+|d|²=1 yield
\[
|q_{i\to j}|^2=\cos^2(\pi k/n)+\varepsilon^2\sin^2(\pi k/n),\quad
k=\min(|j-i|,n-|j-i|).
\]
Distinct k give distinct radii. For k<n/2 the unoriented midpoints form a regular n-gon. The flag directions on that shell are two angular translates of it, at offsets ±arctan(ε tan(π k/n)) from each midpoint ray. Choose for example 0<ε<tan²(π/(2n)): the offsets lie strictly between 0 and π/(2n), since tan(π k/n)≤cot(π/(2n)). Thus the two n-site rings are disjoint. At even n the diameters instead live on a ring of radius ε; the two flags of a diameter occupy opposite rays, separating the diameters whose midpoints all collided at zero.

There are n binary choices in each non-diameter shell, with n/2 in the last diameter shell when n is even. These add up to binomial(n,2), exactly the uncompressed orientation budget. If a Hamiltonian spine is fixed along labels, all but one comparison on the length-one shell are fixed and the remaining comparison closes the circle. At n=9 the free positions split **1+9+9+9=28** rather than as the Young staircase 1+2+...+7. At n=8 the split is **1+8+8+4=21**. Neither arrangement beats the information bound. The staircase exposes deletion along the order; the annuli expose a rotation, chord length, the closing arc, and an exceptional diameter channel. An 8×8 board of two nine-site tilings still has two sets of chord choices and its eight shared spine bits; the circular dual rearranges those bits rather than discarding them.

## 2. Two disk theorems: at the center the readout is blind; off center one exact scan suffices

The ordinary unweighted centered disk count of the flag set is independent of the tournament: every unordered edge contributes one fixed-radius flag. It forgets *all* directions, not just some. Orientation is carried by the angular phase; one may read it by Fourier inversion separately on the finite angular sites of each shell.

There is a sharper inverse if exact radii are allowed. For the full finite list of prospective flags choose a center c outside the perpendicular bisectors of every two flags. The squared radii |q−c|² are all distinct. The jump set of the single scalar function r↦# {selected q: |q−c|≤r} then recovers all arcs, by looking up the labeled flag of each jump. If u has distinct projections on the flags, each pair forbids at most one c on c0+tu. This gives a deterministic finite selector: among any 1+binomial(M,2) sample parameters, with M prospective flags, at least one works. The same generic-line argument applies starting near a named triangle center. It is not a Gauss discrepancy bound; it uses resolution of individual radii, not a coarse asymptotic.

To relate literally to lattice colors, choose n generic rational points on the same circle rather than equally spaced ones, and rational ε; generic choice makes the finite flags distinct. Rational points of a rational conic with a rational point are dense in its real oval (use lines through the rational point). After common scaling the flags belong to the square lattice. The same construction works in integer coordinates for x²+xy+y² and 2x²−3xy+2y² on suitable rational level sets, using the corresponding Euclidean embedding. These give square, triangular, and the previous Mittenpunkt metric of discriminant −7. A flag indicator is a color on the lattice, not the ordinary unweighted lattice. The unweighted formulas remain those of the prior note: at the square cell center, two cosets refine the square lattice; at the equilateral centroid, three cosets refine the triangular lattice; the primitive right-triangle Mittenpunkt selects an ideal of index D in the −7 coordinates. The triangular lattice and the centers of hexagonal Voronoi cells are the same sites; its triangle faces, read as a dual graph rather than as center sites, produce the honeycomb with two vertex types. Thus the triangular/honeycomb duality does not introduce a third independent radial discrepancy.

A smooth exact replay is also possible. For distinct projected flags u·q_i and fixed λ>0, sample the weighted Gaussian count centered at tu for t=0,...,M−1, with u unit. Multiplication by exp(λt²) leaves a Vandermonde system with nodes exp(2λ u·q_i) and unknowns equal to the flag indicators times exp(−λ|q_i|²). No uniform conditioning claim follows.

## 3. A one-center orientation obeys a rank-two law; a moving center generates every tournament

Do not confuse the previous flag encoding with the restricted rule
\[
i\to j\quad\Longleftrightarrow\quad A_{ij}(c)=\det(p_i-c,p_j-c)>0.
\]
Exclude centers on any edge line. Set x_i=(p_i-c)_1 and y_i=(p_i-c)_2, so A=xy^T−yx^T. Every four-site Pfaffian vanishes:
\[
A_{12}A_{34}-A_{13}A_{24}+A_{14}A_{23}=0.
\]
A cyclic triple with a common source or sink has all three signed terms of the same sign in that formula (check the order 1->2->3->1 and 4 a source; the other orders differ by an overall Pfaffian sign). No positive rescaling of the individual edge magnitudes can repair such a sign pattern. This is a four-site obstruction to a one-center geometric representation. Equivalently, in a geometric orientation all out-neighbors and all in-neighbors lie in open semicircles, where orientations are transitive by angular order. This is the known local-transitivity condition; see [Coregliano](https://arxiv.org/abs/1503.04124). Our use is to diagnose exactly what the naive Jacobian signs lose, while the flag encoding remains unrestricted.

Now vary c. The signed area A_ij(c) is affine in c and vanishes exactly on the line p_ip_j. For points on a circle no three are collinear. Choose a probe line transverse to all these edge lines and missing their finitely many intersections. As c runs along it, every arc flips exactly once and flips alone. In edge-flip coordinates relative to the first orientation, the frames are 0,B_1,...,B_E with B_i the first i basis bits turned on, where E=binomial(n,2). The consecutive differences are the individual coordinate bits. There is a unique XOR expansion of each tournament's flip word b in the basis B_1,...,B_E: its i-th coefficient is b_i xor b_(i+1), taking b_(E+1)=0. In particular the exact number of nonzero snapshots required in this dictionary is the number of those transitions, and a run [a,b] is simply B_b xor B_(a−1). This is a composition theorem for center orientations, not a claim that their sign rank stays two under XOR. It is also a useful change to the old cut-switch construction: moving the geometric center can flip one pair at a time, whereas switching one vertex usually toggles many.

For the right triangle (0,0),(4,0),(0,3), G=(4/3,1) and M=(18/11,12/11). The actual line G+t(10,3) contains M at t=1/33; its three flip times are −1/3, −2/15, 2/21. Both centers lie in the same orientation chamber, but G and M act differently on the old circle count: their translation orders modulo the square lattice are 3 and 11. This gives an explicit instance where orientation data are identical but arithmetic center phases differ.

## 4. K5 and K3,3: circular crossing is visible, and not the planar crossing number

In a convex circular embedding a pair crosses iff its four endpoints alternate. This is also an oriented-area test: det(p_j−p_i,p_k−p_i) and det(p_j−p_i,p_l−p_i) have opposite signs, and the reverse side test also holds. Each four sites of K5 contribute a crossing, for five pairs total; the graph on its five crossing diagonals is a 5-cycle. In K3,3 the number depends on the circular word of the two shore labels: 3 for ABABAB, 5 for AABABB up to rotation/reflection and shore swap, 9 for AAABBB. Indeed each of the nine choices of two from each shore contributes exactly when those four selected colors do not alternate; the three words have respectively six, four, and zero alternating selections. At the 3 minimum all crossing pairs are between the same three opposite chords. These are numbers of crossing pairs in a convex drawing (at the regular hexagon a single central concurrence represents three pairs; perturb the vertices to separate the crossings).

There is a companion algebraic contrast: the full K5 skew matrix has odd order, so its full determinant vanishes automatically; use the four-site Pfaffians. For K3,3, order sites by shore, blank within-shore positions, and put C=(A_ij) on the cross block. Then det of the full skew block matrix is det(C)². In a one-center model the cross block C has rank ≤2, so its 3×3 determinant vanishes before the signs are taken. Blanking entries or storing only signs are distinct operations: the determinant identity is for the signed areas, not arbitrary ±1 cross blocks. Neither constrained circular placement is equivalent to ordinary planarity or to the planar crossing number.

## 5. What the Jacobian analogy actually buys

The crossing and center computations are finite Jacobians of affine maps: det(p_j−p_i,p_k−p_i) is the signed Jacobian of an affine triangle chart. Another exact inverse is obtained by taking differences of squared probe radii. With three noncollinear flags q0,q1,q2, the map c↦(|c−q1|²−|c−q0|², |c−q2|²−|c−q0|²) has the constant nonzero Jacobian 4det(q1−q0,q2−q0) and is globally invertible because the quadratic terms cancel. Thus the right paired observables make the decoder affine. The algebraic Jacobian conjecture is not reached by this cancellation: it would require controlling nonlinear polynomial maps, not just choosing good affine readouts.

A complementary warning uses area coordinates (s,θ) with s=r²/2. On the punctured plane, (s,θ)↦(s/k,kθ) has Euclidean Jacobian one and is k-to-one. The global information is angular winding around the missing origin. It is not a polynomial counterexample in the plane. In the flag arrangement, retaining the exceptional diameter ring serves the analogous bookkeeping purpose: a zero midpoint is not a license to erase the direction.

## Small replay

- n=8 shell sizes 8,8,8,4; n=9 sizes 9,9,9,9. Fix the n−1 forward consecutive arcs and the first shell retains one bit.
- For the convex K3,3 counts, sum [c_i != c_k][c_j != c_l] over i<j<k<l for the three displayed words.
- For the center line of (0,0),(4,0),(0,3), substitute c(t) into y=0, x=0, 3x+4y=12.
