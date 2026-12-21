# The last checkerboard rung is a whole family

The [248-contact terminal calculation](https://github.com/eliottcassidy2000/math/blob/6e67eb1a4248d33418ea9bda18d15846b5e09daa/research/hadamard-248-contact-checkerboard-complete-third-rung.md) and [Euler's independent sign lift](https://github.com/eliottcassidy2000/math/blob/0003811bbb214da986b1908565f922e5df31dd5d/research/euler-248-contact-third-automorphism-rung.md) extend without any lattice hypotheses.

Over F2 let U have dimension 2 and Y dimension d≥2. Let K be the field F4 acting on U and let R be either F2·I or K. Define the class-two group P_R with center Z=(U⊗Y)⊕U and two elementary abelian shores U and Y⊕R, with all commutators across them given by

    [u,(y,r)]=(u⊗y,ru).

One concrete multiplication on the set Z×U×(Y⊕R) is to add each coordinate and add the displayed bilinear pairing of the first point's U coordinate with the second point's Y⊕R coordinate to the center. Bilinearity proves associativity. Let G_R=P_R⋊(GL(U)×GL(Y)), with the prescribed actions on the shores, including conjugation on R and the induced action on the center.

Then G_K is complete and Aut(G_{F2·I}) is G_K, via the inner embedding followed by adding one explicit outer involution. Their orders are respectively

    2^(3d+6) · 6 · |GL_d(2)|       and       2^(3d+5) · 6 · |GL_d(2)|.

At d=2 this gives 147456 and 73728. At d=3 it gives 33030144 and 16515072. These are group-theoretic extensions, not claims of new geometric realizations.

## Why an arbitrary d causes no extra outer automorphisms

P_R is the 2-core: GL_d(2) has no nontrivial normal 2-subgroup, since any 2-group acting on the natural binary space has a nonzero fixed vector (count orbits on the odd number of nonzero vectors), and the fixed subspace of a normal subgroup is invariant under the irreducible full group. The center of P_R is exactly Z and all central directions are commutators. Square-zero elements modulo Z form exactly the union of the two shores, since a nonzero r is invertible. Their dimensions differ.

Normalize the induced GL(U)×GL(Y) action on the shores. Any compatible linear maps on them have top map a∈GL(U). Their other map preserves Y and R after the following intrinsic check: GL(Y) is the kernel on U, Y is the span of differences under that kernel, and R its fixed subspace. The map on Y is in GL(Y). Remove both a and that Y map by an inner element of the Levi subgroup. The remaining map on R must commute with conjugation by GL(U), hence fix I. Evaluating the bracket at I forces the identity map on the final U in Z; evaluating it at arbitrary r forces the identity on R. This argument does not need any theorem classifying automorphisms of GL_d(2), including at exceptional small ranks.

Thus only central shears modulo inner shears can remain, and their class must be invariant under the Levi action. The quotient of Hom(Y⊕R,Z) by the inner U has no first-C3 invariants, by exactness of invariants under an odd group. In the remaining Hom(U,Z), quotient by the inner Y⊕R splits off (End U/<I>)⊗Y, which has no GL(Y)-fixed vector. The last piece is End U/R. The first C3 has centralizer K in End U, so this piece has exactly one invariant dimension for R=F2·I and zero for R=K. Automorphisms trivial on the core are inner via the same fixed-free C3 cocycle argument as at d=2. Both full groups are centerless.

For R=F2·I, choose T in K with T²+T=I. Add the shear Tu on U and send g in the Levi to (I)^sign(g_U) g, where (I) means the element of the second shore labeled I. This is an outer involution, and together it and the old R form the new shore Y⊕K, with conjugation action exactly as above. It exhausts the one invariant dimension. The terminal case exhausts all automorphisms by inner ones.
