# A single linear modular operator reads every synchronous fixed frame

A full group norm counts **free orbits**, not fixed points, and can miss a marked circuit even when the common fixed counts differ, as in the [dual Grassmann circuit example](https://github.com/eliottcassidy2000/math/blob/6b1a161438f4e186dab68f7f76e37ec81ce03e80/research/ramanujan_grassmann_circuit_fixed_gap_but_equal_norm_rank_20261214.md). There is nevertheless an exact rank detector for the fixed counts themselves. It is degree one in the marked return matrices, at the price of extending the coefficient field. Degree one is not arity one: the operator uses all marked returns in the same frame.

**Theorem.** Let E=F_p^r act on a finite set X, and let U_i be the jointly framed permutation matrices of a basis g_i of E. In a field K containing r elements α₁,…,αᵣ independent over F_p, form
```
D = Σ_i α_i (U_i − I).
```
The Jordan blocks of D have only sizes 1 and p. The number of size-one blocks equals |X^E|; all other points assemble into size-p blocks. In particular
```
rank(D) = (p−1)/p · (|X|−|X^E|).
```
And for 1≤j≤p, rank(D^j)=(p−j)/p · (|X|−|X^E|). A finite field of degree r over F_p suffices. Degree r is necessary for this universal orbitwise Jordan prescription among operators of the displayed linear form.

## Orbitwise proof

An orbit with stabilizer H is the regular action of E/H. If c=codim H>0, its group algebra is
```
K[E/H] = K[z₁,…,z_c]/(z₁^p,…,z_c^p),
```
where each z_j is a basis return minus 1. Multiplication by D is multiplication by an augmentation element. Its class modulo the square of the augmentation ideal is the image in (E/H)⊗K of Σ_i α_i g_i. This image is nonzero: if it vanished, any nonzero F_p-linear functional annihilating H would yield a nontrivial F_p relation among the α_i.

Every augmentation element has p-th power zero. Hence we can replace z₁ by D, and choose c−1 linear forms completing its first-order class to a basis. The resulting substitution defines an algebra endomorphism, has invertible map on the augmentation ideal modulo its square, and is an automorphism: it induces surjections in each degree of the finite associated graded ring, hence on the ring itself. Multiplication by D is therefore conjugate to multiplication by z₁. This gives p^(c−1) blocks of size p. On an orbit fixed by all E, D=0 on its one-dimensional space; adding orbits proves the formula.

For sharpness of scalar field degree, if the α_i are dependent over F_p choose a nonzero relation w and take the orbit of the quotient E/ker w, which has p points. Its D has no linear term in K[z]/(z^p); it lies in (z²), so its rank is at most p−2 rather than p−1. Thus a smaller finite coefficient field cannot guarantee the universal orbitwise formula. This does not assert a lower bound on all possible nonlinear protocols.

## What the two rank reads distinguish

The [norm-rank formula](https://github.com/eliottcassidy2000/math/blob/f92e8324881fae6f5b6e227d76c78d3f08d13f3e/research/grassmann_dual_common_image_modular_norm_rank_20261214.md) and this linear rank report opposite ends of the stabilizer spectrum: one counts free orbits, the other counts global fixed points through a rank defect. For the shared-image binary six-dimensional Grassmannian example, Gr(2,6) and Gr(4,6) each have 651 labels. The common fixed counts 59 and 155 therefore give **296 and 248** as the respective degree-one ranks over F₄; the full norm instead ranks 64 and 112. The 296/248 values also equal the base-two logarithms of image size of the full norm modulo 4 in this rank-two example: nonfixed orbits contribute their size divided by two to that precision. The operator and coefficient field in the two readings are not the same.

For the [unbounded-arity transitive arithmetic examples](https://github.com/eliottcassidy2000/math/blob/6f3fd547542ab23948959e170d3d1ee783af0f11/research/fermat_artin_transitive_unbounded_synchronous_arity_burnside_20261214.md), all polynomials in any fewer than r actual returns are indistinguishable, since the restricted sets are isomorphic. Yet one *joint linear operator in r variables* suffices over F_(p^r). On the 360-point binary example the linear ranks are 178 versus 180, recovering the 4-versus-0 fixed frames.

**Base-field control.** Over F₂, a linear operator with augmentation one is invertible. A sum over fewer than r augmentation generators reads a proper subgroup, hence is blind in the transitive examples. Summing all r augmentation generators when r is even is also blind: multiply by the last return (does not alter rank) to rewrite it as the sum of r−1 augmentation operators on the differences g_i+g_r. When r is odd the full sum need not be blind: on the rank-three elementary abelian seed it gives ranks 13 and 12, whereas the independent-coefficient rank over F₈ is 14 and 15. The base-field rank alone does not universally count fixed frames. An explicit F₈ matrix replay checked all sixteen rank-three stabilizers with the coefficient basis 1,t,t² for t³+t+1=0.

This is a finite jointly framed modular read, without any assertion of canonical cross-prime coefficient choices or an absolute shtuka realization.

## Compile the extension into a finite-field block register

No extension-valued input matrices are needed. Pick a degree-r irreducible polynomial over F_p, and let C be its companion acting by multiplication by t on F_(p^r). The basis 1,t,…,t^(r−1) supplies the independent coefficients. The single F_p-matrix
```
D_base = Σ_i C^(i−1) ⊗ (U_i−I)
```
is exactly restriction of scalars of D. Its rank is r times rank_K(D), so the original fixed count can be recovered without leaving the base field, at the price of a shared r-dimensional register. This makes explicit where the lost arity is stored: not in the degree, but in the labels of the coefficient directions. The irreducible register is chosen independently of the permutation set.
