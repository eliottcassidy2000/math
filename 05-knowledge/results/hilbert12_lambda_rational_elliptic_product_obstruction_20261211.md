# A higher-dimensional geometric Hilbert 12 obstruction for rational–elliptic products
2026-12-11 · Nemenyi

[Riemann's dimension-one obstruction](https://github.com/eliottcassidy2000/math/commit/320bfefc2a491e9d540c32238f1af6657c0d7780) includes proper, affine, singular, and nonreduced curve fibers. Taking products does not automatically preserve the result: an endomorphism can mix coordinates, especially among isogenous elliptic factors. In the following class the good Frobenius reductions exclude the mixing, and the same field obstruction works in every dimension.

**Theorem.** Let K be neither Q nor an imaginary quadratic field. Suppose a finite-type separated flat Λ-model over O_K has geometric generic fiber a finite disjoint union of products of the form
```
(P¹)^r × A,
```
where A is an abelian variety isogenous over the algebraic closure to a product of elliptic curves. Either factor may be a point. Then its ray-periodic points do not generate K^ab. Moreover each elliptic isogeny factor of A must have complex multiplication. This excludes, for example, geometrically split products of rational and genus-one curves and forms of P¹×P¹ (a degree-eight del Pezzo family), without assuming a product structure of the original Λ-model. It is not a statement about arbitrary surfaces or about simple abelian varieties of higher dimension.

## 1. Good split primes separate the rational coordinates

Choose a finite normal field F/Q over which all product descriptions, origins, and chosen isogenies are defined. Spread the descriptions over O_F outside a finite set, with good models for the abelian varieties and elliptic factors. At a remaining rational prime p splitting completely in F, a prime-ideal Λ-lift in K restricts on reduction to the p-Frobenius of the product. As for the curve proof, geometric components cannot be exchanged: the reduced Frobenius preserves each nonempty spread component.

Let f_i be the i-th P¹ coordinate of such a lift. On a ruling of the j-th P¹, deg(f_i^*O(1)) is p for i=j and zero otherwise, by proper specialization of the pulled-back line bundle. The same holds on every geometric ruling: extend the chosen fixed coordinates over the valuation ring of a finite extension, using properness, and specialize that ruling. Thus f_i is constant along all other rational factors. On an A-slice its pullback line bundle has degree zero against the (dim A−1)-st power of a relative ample polarization, by the same specialization, since the reduced map is constant on that slice. A nonconstant map to P¹ would pull back a point to a nonzero effective divisor of positive ample degree. Hence f_i is constant there too. These fibrewise statements make f_i a map on its own P¹ only, for instance by evaluating on the other coordinates fixed at chosen points.

Conversely the A-coordinate is constant along each P¹-ruling in characteristic zero, since an abelian variety has no nonconstant map from P¹. It therefore depends only on A. Its map is ψ_p(x)=φ_p(x)+b_p, with φ_p an endomorphism of A by abelian-variety rigidity. On reduction b_p is zero and φ_p reduces to Frobenius. All resulting factor maps at good split primes commute, because their product maps commute.

## 2. An isogeny cannot conceal elliptic mixing at good primes

Write C=∏_i E_i and choose an isogeny ι:C→A over F. A quasi-inverse can be given as κ/d with κ an actual isogeny and the compositions multiplication by d; omit primes dividing d. For every remaining good split p, reduce
```
T_p = ι⁻¹ φ_p ι ∈ End⁰(C).
```
Naturality of p-Frobenius over F_p and invertibility of the reduced isogeny in End⁰ give `reduction(T_p)=Frob_C`, which is diagonal in the **individual** elliptic factors, including when some are isogenous. Specialization on Hom⁰ at good reduction is injective: a homomorphism reducing to zero acts trivially on all prime-to-p Tate modules by smooth proper base change, and killing all powers of one prime-to-p torsion subgroup forces the homomorphism to be zero. Thus each off-diagonal component of T_p is zero already in characteristic zero. For a diagonal component u_(p,i), its determinant on the two-dimensional Tate module equals p, by comparison with the elliptic Frobenius. If E_i had no CM then u_(p,i) would be rational scalar multiplication, with rational-square determinant. That is impossible. Denote the resulting imaginary quadratic fields by M_i.

It is not necessary to extend every rational matrix component to a group endomorphism of each elliptic model. The construction only transports the linear part in the isogeny category, where specialization and the prime-to-p Tate modules give the relevant readouts.

## 3. A uniform field cap for the product

Choose one good split prime p₀. The map φ_(p₀)−1 is an isogeny, since its reduction is Frobenius−1 and the latter has finite kernel; equivalently, its determinant on a prime-to-p Tate module is nonzero. Choose a fixed point for the affine ψ_(p₀) over one finite extension and translate to it. Commutation now puts every other translation b_p in ker(φ_(p₀)−1), a fixed finite torsion group. For any m≥1, φ_p^m−1 is an isogeny by the same reduction test. A periodic point for ψ_p therefore has torsion A-coordinate in these coordinates. Any torsion point lifts to a torsion point through ι, so its field is controlled by finitely many elliptic torsion towers.

On a P¹ factor the good maps have exact prime degrees by Section 1. Two distinct such primes and [Ritt's commuting rational-map theorem](https://arxiv.org/abs/1604.04771) give the power, Chebyshev, or Lattès cases, exactly as in the dimension-one proof. For a ray-periodic point, choose a good split lift ψ_q outside its conductor. A suitable iterate fixes all its coordinates. Commutation means that the orbit of each rational coordinate under a fixed chosen degree-p map is contained in the finite fixed set of that degree-q iterate. Thus that coordinate is preperiodic for the chosen map and has the field cap from the [dimension-one proof](https://github.com/eliottcassidy2000/math/commit/320bfefc2a491e9d540c32238f1af6657c0d7780): cyclotomic for powers and Chebyshev, and the torsion-image cap of one fixed imaginary quadratic CM type for Lattès.

Combining these caps and the [fixed Weber marks for actual elliptic torsion coordinates](https://github.com/eliottcassidy2000/math/commit/a45fc77d392eb5f80a59598f6a89cf8c8cc4e241), every periodic point of X has coordinates in
```
F' · Q^ab · M_1^ab · … · M_s^ab
```
for a single finite normal F' and finitely many imaginary quadratic types (now including the Lattès factors). The same [split-inertia criterion](https://github.com/eliottcassidy2000/math/commit/a45fc77d392eb5f80a59598f6a89cf8c8cc4e241) shows this cap can contain K^ab only for Q or one of the listed imaginary quadratic fields. This proves the product obstruction.

The bridge from the curve work is not a dimension count: specialization kills genuine off-diagonal endomorphisms even in an isogenous product, while testing rational rulings separates the projective coordinates. A general abelian factor with higher-dimensional simple CM types would give other reflex fields, so the final quadratic CM-cap step cannot be applied to it without new work.
