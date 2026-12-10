# The Dickson-open Habiro ring, including its nilpotents

In the strict component model for the additive cover `t ↦ t^(p^e)+ut`, let
`W=(F_(p^e),+)`, `H=F_(p^e)^× ⋊ C_e`, `G=W⋊H`, and
`Q=BW/H`. Use the characteristic class `z` of
[the Borel localization](gauss_habiro_cech_global_torsion_and_localization_20261210.md);
write `ζ` for its Borel image and `D` for the restriction of `ζ` to
`W`. There is an exact graded-ring isomorphism
`H*(Q,F_p)[1/z] ≅ (H*(BW,F_p)[1/D])^H`, **not only after reducing**.

Put `A=F_p[x_1,…,x_e,1/D]^H`, with the polynomial generators in
degree one at p=2 and degree two at odd p. The ring is `A` at p=2.
At odd p it is the exterior algebra over `A` on e generators of
degrees `1−2p^i` for `0≤i<e`. In particular its nilradical then
has nilpotence index exactly e+1. Wild Frobenius contributes neither
another component nor additional nilpotents on this open.

## 1. The open carries an ordinary étale torsor, even in the wild case

The restriction D is, up to unit, the product of all nonzero
Fp-linear forms in the x coordinates: at odd p these are the first
Chern classes of the nontrivial characters of the complex regular
representation. A geometric point of the Dickson open therefore
has coordinates linearly independent over Fp. A matrix in
`GL_e(F_p)` fixing this point fixes that ordered independent tuple,
and is the identity. The H action on the open is free, not just
generically free. By [the finite free quotient theorem, Stacks
07S7](https://stacks.math.columbia.edu/tag/07S7), the open is a
finite étale H-torsor over Spec A. The additive orbit trace
`N_H: F_p[x,1/D] → A` is consequently onto: after the faithfully
flat torsor base change it is the sum of |H| coordinates, a
surjection also when p divides |H|. Fix a degree-zero element b
with `N_H(b)=1` (take the degree-zero component of any solution).

There is also a constructive trace witness that uses no quotient
theorem. Choose a Sylow p-subgroup P of H, triangularize P over Fp,
and let U be the full unitriangular subgroup whose i-th coordinate
runs through `x_i+V_(i−1)`, with `V_(i−1)=span_Fp(x_1,…,x_(i−1))`.
For each i set `F_i(T)=∏_(v∈V_(i−1))(T−v)`, a polynomial whose
derivative at every root is the same nonzero polynomial
`F_i'(0)` by translation. Lagrange interpolation of
`T^(p^(i−1)−1)` gives
`Σ_v (x_i+v)^(p^(i−1)−1)=F_i'(0)`.
The rows of a unitriangular matrix are independent choices, so the
orbit sum of `f=∏_i x_i^(p^(i−1)−1)) is
`d=∏_i F_i'(0)`. The sum d is U-invariant and divides `D^(e−1)`
up to a unit, because each factor uses each nonzero form at most
once. Hence `N_U(f/d)=1`. Summing translates of f/d over
representatives for P\U gives an element with P-trace one.
Dividing that element by the prime-to-p index [H:P] gives b.
Thus one may take b with denominator `D^(e−1)`, returning to the
original coordinates if necessary. In particular for every
unlocalized invariant y, the class `D^(e−1)y` is the restriction of
an unlocalized transfer on G.

## 2. The top class removes every competing elementary abelian subgroup

For an elementary abelian E in G on which the permutation action
is not transitive, the reduced representation has a fixed line:
the dimensions of the invariant spaces count the orbits, minus
one after reduction. The top class vanishes on E. A transitive
abelian faithful action is regular, since all point stabilizers
coincide. So a transitive E would have order p^e, and its image in
H has order p^k. Projection of this image to C_e is injective
because the scalar kernel has order prime to p.

If k>0, a generator of that image is `u σ` with σ of order p^k.
The norm of u along σ is one because `(u σ)^(p^k)=1`; multiplicative
Hilbert 90 conjugates this element by a scalar to σ. Since E is
abelian, its translation intersection is fixed by the generator.
Its dimension e−k is therefore at most e/p^k. But p^k divides e,
so this inequality implies `p^k−1≤k), leaving only
`p=2, k=1, e=2`. In that exceptional case the lift in E has order
two. After scalar conjugation its translation part is fixed by
σ, and hence lies in the same fixed line as E∩W. The orbit of zero
stays in that line, contradicting transitivity. This argument is
about elementary abelian subgroups: the affine group on four
points also contains a regular cyclic subgroup of order four.

Thus W is the only transitive elementary abelian subgroup. By
[Quillen's nilpotence detection](https://annals.math.princeton.edu/1971/94-3/p09),
the kernel of localized restriction to W is nil: if a localized
class lies in the kernel, some power of ζ times its numerator
restricts to zero on W; multiply again by ζ to make it vanish
on all the other elementary abelian subgroups. Apply detection
to the resulting unlocalized class.

## 3. Transfer upgrades detection to an isomorphism

Write R for the localized Borel ring and S for the localized
cohomology of W. Restriction r and additive transfer t extend
to these rings by the projection formula. Normality of W gives
`r t=N_H` by the double-coset formula. For y in S^H,
`r t(b y)=y`, giving an explicit preimage of every invariant,
including the odd-degree ones. Also let `c=t(b)`. It satisfies
`r(c)=1` and `c²=t(b r(c))=c`. The idempotent 1−c lies in the
nil kernel from §2 and must be zero. Then for a in ker r,
`a=a c=t(r(a)b)=0`. This identifies R with S^H, and the
strict-to-Borel localization identifies R with the stated
localization of Q. No degeneration of an unbounded localized
spectral sequence is needed.

## 4. The odd nilpotents have an explicit Moore basis

At odd p write `H*(BW)=F_p[x]⊗Λ(y_1,…,y_e)` with
`β(y_j)=x_j`; x and y transform by the same Fp matrices.
Let `M_(ij)=x_j^(p^i)` for 0≤i<e, and set
`(η_0,…,η_(e−1))=(y_1,…,y_e) M^(-1)`. The Moore determinant
is homogeneous of degree `1+p+…+p^(e−1)` and factors as one
linear form from each Fp-projective line in the dual variables:
each such form divides the determinant by column dependence,
and their product has that degree. It is invertible on the
Dickson open. Both M and the row y transform on the right by
the same matrix, so each η is invariant. The η's are a basis
over the localized polynomial ring; uniqueness of the exterior
expansion identifies its H-invariants coefficientwise with A.
The top exterior product is nonzero, proving the exact
nilpotence index. As a check, in rank e=1 this gives the familiar
`F_p[x^(p−1),x^(-(p−1))] ⊗ Λ(y/x)` at odd p. In binary
rank two, A is `F_2[d_2,d_3,1/d_3]` since H is GL_2(F_2);
this agrees with the directly computed strict ring after its
square-zero connecting ideal is killed. At odd p the mod-p
Bockstein acts on the displayed generators by `βη_0=1`,
`βη_i=0` for i>0, because β kills the polynomial matrix and
its first row is x. Thus the localized Bockstein complex is
contractible as well.

The torsor and Moore frame are on the translation polynomial
open. The cohomology claim is about the strict component model,
not the cohomology of an actual analytic Habiro chart.
