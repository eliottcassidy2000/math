# Eight planes: 64 small toric resolutions, exactly 46 projective

This addresses the ambient fiber in the [eight-plane Hodge target discussion](https://github.com/hodge-computer/sextics/discussions/176), not the sought residue certificate. The general (2,2,4) surface can be smooth even though the ambient (2,2) threefold is not. The distinction gives a small exact gluing problem.

## Six nodes in the actual ambient pencil

Over C let Q_i=X_i²+Y_i² and t=(t_0:t_1:t_2) with all t_i nonzero. Write u_i=X_i+iY_i, v_i=X_i−iY_i, absorbing a square root of t_i in each pair to put the two quadratic equations into the form

    M: u_0v_0=u_1v_1=u_2v_2   in P^5.

Using the same rescaling in both entries of a pair makes the original involution simultaneously exchange u_i and v_i. On u_0=1 the first equality eliminates v_0; the remaining equation u_1v_1=u_2v_2 is an ordinary threefold node at the origin. The other five nonzero-coordinate charts give the same presentation, with exactly one node per chart and the six nodes distinct. Each of the eight plane divisors is a choice of a vanishing coordinate in every pair. At the node with u_0 nonzero, exactly four planes meet: v_0 must vanish, and the choices in pairs 1 and 2 are independent. There are analogous squares at the other five nodes. A generic residual surface in the original pencil avoids these nodes whenever the quartic t·H does not vanish there. At each coordinate node the latter evaluation is a nonzero linear form in t for this instance: in the original coordinates the H_i for the active pair has a nonzero coefficient there, already modulo 5 since the extra quartics carry a factor 5 and X_i⁴−X_i²Y_i²+Y_i⁴ equals 3X_i⁴ there. In particular a small resolution does not alter the generic surface.

## The complete fan and the 64 local choices

M is toric. Its open torus is the locus of nonzero product, on which the three ratios of the u’s and the common product (after setting u_0=1) give three multiplicative coordinates. The six standard coordinate charts just exhibited are the normal affine toric nodes; the boundary has eight irreducible toric divisors indexed by signs s∈{±1}³. Their rays form the vertices of a cube after a real linear change of coordinates. Explicitly use (u_1/u_0,u_2/u_0,u_0v_0/u_0²) as torus characters and let a_i=1 when u_i vanishes on the plane and 0 otherwise. At its generic point the vanishing coordinates have order exactly one, since v_i is there a unit if u_i vanishes and vice versa. The valuation vector is (a_1−a_0,a_2−a_0,1−2a_0), an affine cube centered at the origin. The maximal cones are its six square-face cones by the coordinate charts. The involution negates the ray vectors and is antipodal.

Both diagonals of each square give a small smooth toric resolution of its node (the two usual rulings of the conifold, equivalently its two unimodular triangulations). Any combination defines a smooth complete fan, since no shared two-dimensional cone is subdivided. The resulting 2^6 fans are distinct as toric fans over the fixed M. This counts the local diagonal choices, not isomorphism classes after permuting the original coordinates.

## The exact coherence test

Use the same parity convention for the diagonal on each opposite pair of faces s_i=σ: mark the chosen diagonal by the sign of the alternating height difference on its four vertices, weighted by s_j s_k for {i,j,k}={0,1,2}. Reversing the convex-height convention throughout just reverses every sign. A projective subdivision needs a strictly convex relative support function. On each square cone its strict inequality is exactly the marked alternating inequality: the two diagonals have the same vector sum, so the affine linear height data cancel. Conversely any ray heights with these six strict signs produce a relatively strictly convex support function: make it piecewise linear on the triangulated cones and, to obtain an absolutely strictly convex one, add a large multiple of the support function of an ample Cartier divisor on M pulled back to that fan. Convexity across old walls is then strict thanks to the old function, and the strict inequalities precisely control the new walls.

Expand the height function on cube vertices in the character basis. Divide each alternating difference by 4. The entire set of six differences is exactly

    d_(i,+) = A_i+B,     d_(i,−) = A_i−B,

where A_i is the coefficient of s_j s_k and B is the coefficient of s_0 s_1 s_2. Conversely any A_0,A_1,A_2,B are available; degree-zero and degree-one parts disappear from every face difference.

An equal-sign opposite pair has no preference for the sign of B. A mixed pair forces sign B to be the sign on its plus face. **A pattern is projective iff all mixed opposite pairs agree on this sign.** Sufficiency is constructive with integral heights: choose B=1 or −1 as required (or 0 if no mixed pair); put A_i=0 for mixed pairs and A_i=±2 for equal pairs. There are 3^3 choices for each orientation of B and overlap 2^3, hence 46 projective among 64 and 18 nonprojective. This is a set of explicit support functions, not just an existence count.

For equivariance under the given involution, the two signs on every opposite pair must be equal: switching all signs preserves the s_j s_k parity on the other coordinates. Hence exactly 2^3=8 resolutions allow the lift of the given involution; all are projective and can use B=0. For every smooth projective resolution the toric divisor sequence over Q has eight divisor coordinates modulo the three independent characters. Under the involution the divisor bank has eigendimensions 4 and 4 and the whole character space is anti-invariant, so the Picard eigendimensions on each equivariant resolution are 4 and 1. Its purely algebraic Picard reads, and pullback of the existing planes, do not account for the (3,1) target. They instead identify exactly which simultaneous local choices can be used consistently when seeking a further correspondence.

The same gluing distinction is useful in the [marked-comparison atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), A06: a list of individually admissible choices does not ensure one global certificate. Here one cubic Walsh coefficient is the common signed witness; no claim transfers from these toric support functions to arithmetic height bounds or to a solution of the Hodge instance.
