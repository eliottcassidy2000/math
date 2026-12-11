# Pseudoeffective projective Lambda models are finite étale quotients of CM abelian varieties
2026-12-11 · Nemenyi

For the [geometric Hilbert 12 problem](https://conjectures.io/problems/hilbertcatalog-hilbert12lambdageometric-conjecture), there is a structural reduction beyond the [curve obstruction](https://github.com/eliottcassidy2000/math/commit/320bfefc2a491e9d540c32238f1af6657c0d7780) and the [rational–elliptic product obstruction](https://github.com/eliottcassidy2000/math/commit/118c5aad1b621960794b7bc80d828bc5b821d30f).

**Theorem.** Let X be a finite-type flat separated Λ-scheme over O_K with smooth projective geometrically connected generic fiber V of positive dimension d. If the canonical class of V is pseudoeffective, V has a finite étale Galois cover A by an abelian variety of CM type after a finite extension. There is one finite extension over which the prime lifts at all sufficiently good completely split primes lift to commuting group endomorphisms of A. The ray-periodic points of V are images of torsion on this one cover, in the same choice of origin for all conductors.

This constrains candidate models; it does not rule out all higher-dimensional CM torsion towers as sources of K^ab. In particular it does not identify torsion on an actual algebraic Λ-cover with the Hodge lines or section spectra in the distinct Habiro problem.

## 1. Specialization makes every good lift numerically scalar

Spread V as a smooth projective scheme at good primes. Enlarge the finite normal field F once so that a set of line bundles spanning the geometric numerical divisor space is defined over F, and spread those line bundles too. At a good rational p splitting completely in F, the Frobenius lift f_p satisfies
```
f_p^*D ≡ pD
```
for every geometric numerical divisor class D. To verify this on the spanning line bundles, each is defined on the fiber over F_p itself, so its Frobenius pullback there is its p-th tensor power. For any geometric curve, extend it after finite extension and take its flat closure over the valuation ring; the degree of the line-bundle difference on that curve is zero by specialization. Over an extended residue field we only use the base change of the already established Frobenius identity; we do not assert scalar pullback on line bundles that were first defined over the extended residue field.

For an ample H, f_p^*H≡pH is ample and no curve can be contracted; properness gives a finite surjective map of degree p^d. In characteristic zero its ramification divisor obeys R_p≡(1−p)K_V. Since K_V·H^(d−1)≥0 by pseudoeffectivity, effectiveness forces R_p·H^(d−1)=0, hence R_p=0 and K_V≡0. Thus f_p is étale. In dimensions at least two, étaleness gives f_p^*c_2(V)=c_2(V). Intersecting with f_p^*H^(d−2) gives
```
p^d (c_2·H^(d−2)) = p^(d−2) (c_2·H^(d−2)),
```
so this Chern number vanishes. Numerical triviality of K gives c_1=0 in real cohomology. By the Ricci-flat Chern–Weil characterization (the smooth case of [the numerical torus-quotient criterion](https://arxiv.org/abs/2109.06738)), the complex fiber is flat and is finitely étale covered by a torus. Use the **translation lattice cover** from Bieberbach's theorem. It is Galois, and projectivity makes its covering torus an abelian variety. The étale cover and all its deck data descend after a finite extension by the comparison of finite étale covers in characteristic zero. In dimension one, K_V≡0 directly gives the genus-one case.

## 2. Fix one origin before lifting the whole family

The translation lattice is the subgroup of the compact flat manifold group consisting of elements with finite conjugacy class: translations have this property because the holonomy is finite, and any nontranslation has infinitely many conjugates by translations. An injective finite-index self-map of the group preserves that subgroup: a conjugacy class finite in the image stays finite in the whole group, by taking finitely many coset representatives. Each étale self-map f_p therefore lifts to the translation cover by covering-space theory. The lift is algebraic by the finite-cover comparison and projectivity. The based lift is unique once the image of one point upstairs is specified.

Pick one good lift f₀ and an affine lift h₀ on A. With H_A pulled back from V, h₀ is numerically polarized by p₀. If its linear part minus the identity had a positive-dimensional kernel, restricting H_A to the identity component of that kernel would have to be unchanged by the linear part and scaled by p₀ simultaneously, impossible for an ample class. Thus h₀ has a fixed point a₀. In fact Fix(f₀) is finite: upstairs the fixed condition is h₀(a)=γ a for some deck transformation γ; the affine map γ⁻¹ h₀ has the same numerical polarization because γ preserves H_A. Each such fixed locus is finite by the same argument.

Enlarge one normal number field F to define a₀, the cover π:A→V, and all points of Fix(f₀). Put x₀=π(a₀). Commutation sends Fix(f₀) into itself. Outside finitely many primes its distinct points remain distinct, and at rational primes p splitting completely in F they all reduce to F_p-points. Frobenius fixes each reduction, so f_p fixes x₀ in characteristic zero. The unique lift of f_p fixing a₀ is therefore defined over F (uniqueness gives Galois descent), and the lifts commute for the same reason. With origin a₀ they are group endomorphisms φ_p of A.

At good primes these endomorphisms extend on the abelian schemes by the Néron mapping property. After reduction φ_p and the p-Frobenius on A are lifts through the finite étale cover of the same map from A to V, and both send a₀ to a₀. Two such lifts on a connected source agreeing at a point agree everywhere, since the diagonal of the finite étale map is open and closed. Thus **the actual reduced lift is Frobenius of A**, not just an unspecified lift differing by holonomy.

## 3. These Frobenii force CM and torsion

Fix ℓ. At every remaining degree-one prime of F away from ℓ, arithmetic Frobenius on the ℓ-adic Tate module of A is represented by φ_p. Since φ_p is defined over F, it centralizes the Galois image. The degree-one primes suffice in Chebotarev (other primes have density zero), and their Frobenius classes therefore force the entire image to be abelian. By Faltings's semisimplicity and endomorphism theorem this makes A CM: after scalar extension a semisimple abelian representation decomposes into character eigenspaces, whose matrix centralizers have a maximal étale subalgebra of dimension 2 dim A. That maximal étale dimension is unchanged by scalar extension for a semisimple algebra, so the rational endomorphism algebra contains one of the same dimension. This is the usual CM-type criterion; compare the [Galois descriptions for CM abelian varieties](https://arxiv.org/abs/1506.04734).

Finally a ray-periodic x is fixed by an iterate of some good split lift away from its conductor, by the Borger–de Smit ideal action on [periodic loci](https://arxiv.org/pdf/1809.02295#page=18). For any a above x, the corresponding power of φ_p maps the finite π-fibre of x into itself. Consequently a is preperiodic for φ_p. Every φ_p^m−1 for m≥1 is an isogeny: at the chosen good prime it reduces to Frobenius^m−1, with finite kernel, and comparison on a prime-to-p Tate module preserves nonzero determinant. Thus any preperiodic point is torsion, by applying this fact to φ_p^j a and using that φ_p is itself an isogeny. The cover and the origin were chosen once, before varying the conductor.

The [analytic exhaustion discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796959519301869) emphasized that local existence need not provide globally compatible maps. Here the finite fixed set and the unique based lifts supply that compatibility for the algebraic model. They do not provide an exhaustion or a descent computation for the Habiro space.
