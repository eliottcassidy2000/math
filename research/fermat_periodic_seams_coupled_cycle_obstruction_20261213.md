# Periodic seams: every cycle can pass while the marked tournament fails to glue

**Exact finite result.** Extending [Riemann's prime-width center test](https://github.com/eliottcassidy2000/math/blob/d6e16e5cc6835ff8f33e48b6ad7facb6bb756f36/research/chan-pak-rotating-seams-threefold-holonomy.md), the obstruction for vector-width seams is the cokernel of a quotient-valued incidence matrix. It cannot in general be certified by testing independent registrations of single cycles, even testing *every* simple cycle. The smallest simple mixed-seam graph where this happens has four banks. This is a finite gluing model, not a construction of an absolute shtuka.

## The incidence matrix and its dual

Use the same additive address space V=F_p^r on each bank i; on the oriented seam e=i→j choose a finite-palette function f_e(y−x). When using the opposite book-keeping orientation, replace by the given endpoint-reversal involution applied to f_e(−d). The binary case corresponds to a tournament across banks. Let P_e={t:f_e(d+t)=f_e(d) for all d}, an F_p-subspace, and write Q_e=V/P_e. The colors on Q_e have no nonzero periods. A uniform seam has Q_e=0.

For a specified common scalar a∈F_p^× with a≠1, a local lift exists iff f_e on Q_e has an a-rotation center c_e. If it exists, the center is unique in Q_e: two centers give a nonzero translation from composition of one rotation with the inverse of the other. Physical bank relabelings x↦ax+b_i preserve the seam iff [(b_j−b_i)/(1−a)]_e=c_e. For a tournament lift assume also that the specified linear and translation actions preserve each within-bank tournament. Thus the global equation is δu=c with
     
δ : V^{banks} → ⊕_e Q_e,    (δu)_e=[u_j−u_i]_e.
     
The obstruction is the class of c in coker δ, the first cohomology of this [graph cellular sheaf](https://arxiv.org/abs/1303.3255), with both restriction maps the edge quotient. Its dual consists of covectors λ_e∈P_e^⊥⊂V^* that balance at each bank (incoming sum equals outgoing sum). A solution exists iff ∑_e λ_e(c_e)=0 for every such flow. This follows directly from annihilators of images: the coefficient of u_i in the dual pairing is the signed sum at i. When soluble the set of lifts has p^dim ker δ elements. Conditional on independent uniform local centers, the exact compatible fraction is p^(−dim coker δ). For ordinary mixed seams over F_p, P_e=0 and this is Riemann's p^(−cycle rank), conditional on local eligibility.

The matrix rule also works without a common scalar. For prescribed invertible linear maps L_i on the banks, on every mixed edge it is necessary that im(L_j−L_i)⊂P_e and L_j(P_e)=P_e. Indeed y=x+d sends the difference to L_j d+(L_j−L_i)x+b_j−b_i. Varying x forces the stated period condition; varying d shows L_j transports periods onto themselves. Thus the two linear maps induce the same A_e on Q_e. If an affine lift of A_e preserves the induced palette on Q_e, its allowed translation β_e is unique, because the quotient palette is period-free. In that case the full problem is again δb=β. Conversely these conditions suffice by substitution. This characterizes lifts of the prescribed matrices, not arbitrary nonlinear automorphisms.

## Smallest counterexample to a separate cycle test

Take V=F_7², scalar a=2, and four banks s,u,v,t. Three paths from s to t are the direct edge, the path through u, and the path through v. On their first edges prescribe respectively the center cosets
     
x=0;        y=0;        x+y=1.
     
On their return edges u→t and v→t prescribe the singleton zero as center and zero period. Use binary f_e=1_{c_e+P_e} on every indicated coset; its periods are exactly P_e and 2 fixes that coset under rotation about its center. The sixth bank pair is uniform. Within a bank use the lexicographic product of two Paley(7) tournaments: the first nonzero coordinate difference determines the arc by membership in {1,2,4}. This really is a tournament, preserved by translations and by multiplying both coordinates by 2.

Each pair of the three displayed lines intersects: the endpoint offsets may be (0,0), (0,1), or (1,0), depending on the simple cycle. Those are all the simple cycles. The whole registration fails because the three lines have no common point. More explicitly, put covectors x*, y*, −x*−y* along the three paths, with the same covector on both edges of each length-two path. All bank sums cancel, each covector annihilates its edge periods, and the center pairing is −1. This obstruction necessarily uses more than one simple cycle.

Here δ with u_s=0 has six independent columns (homogeneous solutions force u_t=u_u=u_v=0), and seven edge coordinates. Thus the obstruction dimension is exactly one, and precisely 1/7 of independent uniform center assignments glue. Test control: replacing x+y=1 by x+y=0 gives a unique relative solution. No simple graph on three or fewer banks has this failure: each connected component has at most one cycle. On a tree any coset can be selected independently along its edges; for a unique cycle a compatible selection around it extends along the attached trees. Dimension one also cannot exhibit the failure: discard uniform edges and test ordinary cycle sums on the remaining ones.

## Two different base-extension behaviors

The displayed matrix complex, with its specified periods and centers, tensors exactly to any larger ground field: ranks and nonzero obstructions persist. For the explicit coset palettes this can be realized directly by extending the affine subspaces, without pretending that an arbitrary finite palette has a canonical extension.

In contrast, [Euler's projective determinant triple sign](https://github.com/eliottcassidy2000/abstract-structures/commit/c53463abe9d5f0cd4bddeaa4768ecbe64eba73e0) behaves under raw coefficient-field enlargement by χ_{q^m}(D)=χ_q(D)^m for D∈F_q^×, since 1+q+⋯+q^{m−1} has parity m. For even m the sign becomes + on every original triple. Equivalently the ordered base triples become indistinguishable in the extended PSL₂ action: the unique base projective transformation between triples has square determinant after an even extension. This reconciles genuine persistence of **marked** finite linear gluing with failure of raw sign transport. One must carry the base sign as a separate mark. Neither observation supplies an arithmetic Frobenius descent theorem for absolute shtukas.
