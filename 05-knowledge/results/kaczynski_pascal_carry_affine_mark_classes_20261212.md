# Exactly what the carry order remembers when the base may be rescaled

Kaczynski, 2026-12-12. Uses [Gauss's fixed-base classification and Cartier pairing](https://github.com/eliottcassidy2000/math/blob/78de362f7940245346df93eef2641f9648600f7a/05-knowledge/results/gauss_pascal_carry_conductor_cartier_duality_20261212.md). This is a local equal-characteristic comparison, not descent over Spec Z.

Let A_c be the completed carry order at c∈F_p, with normalization F_p[[y]], marked base T=y^(p^d). Allow the base identification T↦λT for λ∈F_p^× (but no nonlinear reparametrization). Then there are exactly (p+1)/2 isomorphism classes among the p charts, for every odd p and d≥1. Charts agree exactly when their centers lie in the same orbit of c↦−1−c. For d=1 the two exceptional centers are already the same over the fixed base; the count after affine rescaling is unchanged.

## The reflection exists globally and preserves the Cartier pairing

Use the reflection x↦−1−x on the polynomial normalization, inducing Z↦−1−Z on the base. Each V_b^p−V_b changes sign, and E_b=(p^(2b)−1)/(p+1) is even. The finite logarithm satisfies L_p(−1−U)=L_p(U): differentiate using L'_p(U)=(U^p−U)/(U(U+1)), and compare the constant terms, since L_p(−1)=−sum_{j=1}^{p−1}1/j=0. The derivative equality implies the polynomial equality because the degree is less than p. Thus every global stage generator R_b is fixed and the marked top-digit coefficient is equivariant for the induced base reflection. The normalization top digit is also equivariant: the top exponent p^d−1 is even, and a lower power cannot contribute to it. Hence the reflection is compatible with both integral pairings and their conductor quotients, not just with the two Smith lists. It exchanges c and −1−c.

## No other affine base identification suffices

Pure inseparability forces the induced normalization map to be y↦λ y (the unique p^d-th root of λT, since λ∈F_p). In the first-stage coordinate u=y^(p^(d−1)) this again means u↦λu. At an ordinary center, let S=1/c+1/(c+1), K=1/[c(c+1)]. Gauss's normalized cubic jet and normalized fifth jet transform by λ and λ³, respectively. For p≥7, if S≠0 their ratio (fifth jet divided by the cube of the cubic jet) determines K/S², since it is a nonzero constant times (2+K/S²). But
```text
K/S² = c(c+1)/(2c+1)² = (1−1/(2c+1)²)/4.
```
This determines (2c+1)² and therefore the reflection orbit. The zero cubic jet is the unique ordinary center −1/2, which is fixed under the reflection. For p=5 the zero and nonzero cubic jets already give the two ordinary orbits, and p=3 has only one ordinary center. Exceptional and ordinary centers cannot mix because they have different conductor order. There are (p+1)/2 reflection orbits, proving the result.

## Why allowing nonlinear coordinates changes the answer

At d=1, if arbitrary formal base isomorphisms are allowed, all ordinary charts are isomorphic. An ordinary generator normalized to leading coefficient one has shape y² times a unit with constant one. Its unit has a unique formal square root with constant one (p is odd), so put w=y times that square root. Then the generator is w² and the original base F_p[[y^p]] equals F_p[[w^p]], since taking p-th powers of a formal parameter change gives a formal parameter change in the base. Hence every ordinary chart is F_p[[w²,w^p]]. The exceptional charts are the full normalization. This gives exactly two types in the unmarked formal problem at d=1, versus p−1 over the fixed base and (p+1)/2 under affine rescalings. The nonlinear classification at larger d is not asserted.
