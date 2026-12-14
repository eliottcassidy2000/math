# Every Frobenius cycle on projective four-set classes

Write q=p^n. Let F be absolute Frobenius on the PGL₂(F_q)-classes of four-element subsets of P¹(F_q). For every e|n write s=p^e and d=n/e. The exact number fixed by F^e is
$$
 B(s,d)=\frac{s-2+3T(s,d)+2C(s,d)}6,
$$
with T=s when d is even and T=1_{p odd} otherwise, and C=s+1 when 3 divides d and C=η(s) otherwise. Here η(s) is 2 for s≡1 mod 3, 1 for 3|s, and 0 for s≡2 mod 3. In particular this gives every cycle count of F on the projective classes:
$$
 c_\ell=\frac1\ell\sum_{e\mid\ell}\mu(\ell/e)B(p^e,n/e),\qquad \ell\mid n.
$$
The formula treats characteristic two, odd characteristic, and nonquadratic Frobenius in one register. It extends the [even quadratic computation](https://github.com/eliottcassidy2000/math/blob/212d2e180f64adec27d0056e935c08eea88468c9/research/weil_quadratic_frobenius_projective_subset_cycle_index_20261214.md).

## Six rational maps and a semilinear descent

Sharp 3-transitivity identifies the class of an unordered four-set with the orbit of its cross ratio in Ω=F_q excluding 0 and 1, under the six anharmonic maps S₃. Frobenius φ=x↦x^s commutes with these maps. The number of S₃-orbits fixed by φ equals 1/6 times the sum of the fixed-point counts of gφ over g∈S₃ (twisted Burnside). The identity term is s−2. A transposition is conjugate to x↦1−x. If d is odd the fixed points must be individually fixed by the transposition and φ, giving one at 1/2 in odd characteristic and none in characteristic two. If d is even, the equation x^s+x=1 has s solutions in the quadratic subfield by trace surjectivity and none of these are 0 or 1.

A 3-cycle fixes the roots of x²−x+1. If 3 does not divide d, a point fixed by gφ must be individually fixed by g and φ, giving η(s). If 3 divides d, every solution already lies in the cubic subfield. An order-three lift of the 3-cycle in GL₂(F_s) is the negative of the matrix of x↦1/(1−x). Compose this lift with s-Frobenius on F_(s³)^2: the semilinear operator T has T³=1. It has a basis of fixed vectors over F_(s³): otherwise a nonzero covector would annihilate every fixed vector of the form Σ_(i=0)^2 T^i(λv). As a polynomial in λ this has degree at most s², so vanishing on F_(s³) forces the coefficient at λ to vanish for every v, a contradiction. In a fixed basis the semilinear action is coordinate Frobenius and fixes s+1 projective points. None can lie at 0, 1 or infinity in the original chart, since g cycles those points. This proves C=s+1 without assuming a classification of twisted PGL₂ conjugacy classes.

Möbius inversion of the numbers fixed by each power gives the cycle formula. For example, the absolute Frobenius on the eleven four-set classes over F₆₄ has **two fixed classes, one 3-cycle and one 6-cycle**. Its quadratic Frobenius exchanges three pairs, consistent with the quadratic-count formula. Over F₈₁ the absolute Frobenius has two fixed classes, two 2-cycles, and two 4-cycles.

## Exact exceptional list for detecting Frobenius by subsets

If d≥3, B(s,d)≤s, whereas the total class count is at least (s^d−2)/6. This makes the action nontrivial except possibly s=2,d=3; there the unique class is fixed. If d=2 the number of exchanged four-set-class pairs is
$$
 \frac{s^2-4s+3\mathbf 1_{p\mathrm{\ odd}}+2(\eta(s^2)-\eta(s))}{12}.
$$
It vanishes exactly at s=2,3,4. Thus the nonidentity field automorphisms whose four-set action is trivial are precisely:
- F₄, its nonidentity automorphism;
- F₈, both nonidentity automorphisms;
- F₉, its nonidentity automorphism;
- F₁₆, fourth power only.

No smaller subset size can ever move, by sharp 3-transitivity. Over F₄ and F₈, complements already reduce all subset sizes to 4 or below, so Frobenius acts trivially on every projective subset class. Over F₉ the only further size to test is 5: the ordinary and Frobenius-coset Burnside counts are both 2 there (the exact replay is included). Hence every subset class is fixed there too. Over F₁₆ the fourth-power first moved size is 6 by the [existing coset census](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md). Every other nonidentity Frobenius in every finite field first moves a subset class at size 4.

Finally, each moved four-set class is generic. The exceptional anharmonic stabilizers give the unique harmonic and equianharmonic classes (coincident in characteristic three where appropriate), which are Frobenius-stable. A generic class has projective subset stabilizer of order four: the Klein four subgroup of S₄ acts trivially on the cross ratio, and the other six quotient phases are distinct. Thus the number of moved *labeled four-subsets* is (total classes minus fixed classes) times |PGL₂(F_q)|/4.

This is a finite projective classification. The gap between named triples and unordered four-point configurations is located exactly; it is not a descent theorem for arbitrary Grassmann or absolute-shtuka charts.

## Stable four-set classes always have stable charts

The [size-eight nonsplit chart](https://github.com/eliottcassidy2000/math/blob/3a86186ce559f56d6a2323c78681e3b318c048d0/research/grassmann_F16_frobenius_stable_orbit_nonsplit_descent_20261214.md) shows that class stability need not imply chart stability. It cannot happen for four-subsets, in any finite field.

More precisely, take a representative ordered four-tuple with ratio λ. The possible point permutations induced by φ on a stable chart in that projective class are exactly the conjugacy types of σ∈S₄ such that:
- σ has order dividing d;
- the image of σ in the anharmonic quotient S₄/V₄ sends λ to φ(λ) (choose the convention of reordering the tuple by σ).

Necessity is immediate from the permutation of a stable chart. For sufficiency the ratio identity supplies a unique projectivity g taking the four φ-images to the σ-reordered points. Then T=gφ acts on the four points as σ, so T^d is a projectivity fixing three distinct points and is the identity. Lift T to a semilinear map on F_q². Its d-th power is a scalar, which lies in F_s because it commutes with T. Multiply the lift by a scalar whose norm cancels that value (finite-field norm surjectivity follows from cyclicity of the multiplicative groups). The adjusted lift now has d-th power one. The same averaging-polynomial argument as above, with d terms instead of three, supplies a fixed basis. In that basis T is φ, giving a stable chart already over F_q.

To see that an admissible σ always exists, if φ fixes λ use the identity. Otherwise a stable anharmonic orbit supplies g₀∈S₃ with g₀(λ)=φ(λ). The g₀-cycle containing λ has length 2 or 3 and that length divides d. Its length equals the order of g₀, since g₀ itself has order 2 or 3. A transposition of S₃ lifts to a transposition of S₄ and a 3-cycle lifts to a 3-cycle, so the order need not grow. The obstruction at eight points is exactly what this order-preserving lift prevents here.

For example, a stable but nonrational generic ratio of degree two permits a (2,1,1) cycle chart and permits a 4-cycle chart only when 4 divides d. A stable generic ratio of degree three permits the (3,1) chart. The number of stable ratio classes without a parameter representative in F_s is exactly B(s,d)−B(s,1); a lack of a rational ordered parameter is therefore strictly weaker than failure to descend the unordered chart. Thirteen direct field/power checks enumerate φ-stable four-subsets as unions of φ-cycles and recover every predicted fixed class.
