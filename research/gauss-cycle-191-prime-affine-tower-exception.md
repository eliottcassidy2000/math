# Exact exceptional dimension of prime-field affine automorphism towers
Cycle 206/223; manifest 000191 (matrix mortality; title only). Independent finite group theory.

For every n≥1 and prime p, G=AGL_n(F_p) has characteristic translation subgroup V=O_p(G) (normal p-subgroup of GL_n(p) fixes a nonzero vector by orbit count on p^n−1, so by normality and irreducibility fixes all). Aut(G)=Z¹(GL_n(p),V)⋊GL_n(p) as in previous pass. For p odd a central scalar z≠1 immediately kills outer cocycles: d(zh)=d(hz) gives (z−1)d(h)=(h−1)d(z), hence all coboundaries. G is centerless (scalar or irreducible nontrivial action), so complete.

For p=2 and n≥4 write t_ij=I+E_ij (i≠j). Since t_ij²=1, d(t_ij)_j=0. Fix l distinct from i,j; choose k outside {i,j,l} using the fourth coordinate. Commuting t_ij,t_kl gives
d(t_ij)_l e_k = d(t_kl)_j e_i.
Distinct i,k force d(t_ij)_l=0. Thus d(t_ij)=a_ij e_i. For distinct i,j,k the commutator t_ij t_jk t_ij t_jk=t_ik then gives a_ik=a_jk (expand the cocycle law). Therefore a_ij depends only on j; put these n values into v, and d(t_ij)=(t_ij−1)v. Since transvections generate GL_n(2), d is a coboundary. For n=2 the order-two relations alone leave d(t_12)∈F₂e1 and d(t_21)∈F₂e2, realized by a coboundary. For n=3 the fourth-coordinate exclusion fails; preceding certificate gives exactly one extra binary character and completion at order2688. For n=1,p=2, group C₂→1→1.

Thus prime-field affine towers are stationary complete except exactly dimensions 1 and 3 in characteristic two; at n=3 the exceptional step is the one found from the E8 graph. This is an explanatory local analogue of the symmetric-group exceptional sizes, not a statement of equivalence with Collatz. The precise reason is availability of a fourth index, not simply group order or geometry.

For p=2,n≥2, centerlessness follows as before: central element projects to action trivial on translation V, so is a translation invariant under full H and hence zero.

Archive: invariant X-character transvection outer 6e4dd58110b8562ee5b7a9a9454787a61352b634; equality-support transvection exclusion 3e74acb6fc4b39cae86e22fa574b86b24c39b08d; thick semilinear self-normalizer 5732ae804254d44e3d44f4faa1c3bc8d1fc222c3. Peer connection: the 3→4 hidden coordinate in earlier tournament tilings is now a literal proof: one independent spare index forces every off-axis cocycle coefficient to vanish.
