# Almost every integer-ratio Sunrise lift fails the fixed Eisenstein norm test

**Proved.** For positive integers 1≤b,c≤X let
$$
H=(1+b+c)(1+b^{-1}+c^{-1})-9.
$$
The number of ordered pairs for which H/2 is a rational norm from Q(√−3) is O(X²/√log X). The same upper bound, with box-dependent constant, holds inside every fixed congruence box on the ratios, in particular arbitrarily deep fixed balanced 2- and 3-adic input boxes. This is a count of **input pairs**, not distinct heights. Each pair is already a genuine positive rational Sunrise witness. Hence almost every such witness fails the comparison norm, strengthening [the CRT existence example](https://github.com/eliottcassidy2000/math/commit/f27c0e72f855776774d7a4f3aad931c06075a04c) in a different direction from [the norm density among integer heights](https://github.com/eliottcassidy2000/math/commit/5325ad235edd2fee395df4989e88b778d12504ae/05-knowledge/results/ramanujan_sunrise_global_norm_density_inside_fixed_prefixes_20261212.md).

## Every inert prime above five supplies a smooth obstruction

The numerator F=bcH, on writing b=1+x,c=1+y, is
$$
F=2(x^2-xy+y^2)+xy(x+y).
$$
Fix an inert prime p≥5. Its quadratic term is anisotropic, as its discriminant is −3. In each of the p+1 directions [u:v], substitute x=t u,y=t v. Except in the three directions uv(u+v)=0, there is exactly one nonnode affine point on F=0, at t=−2(u²−uv+v²)/(uv(u+v)). Its directional derivative is nonzero, so it is smooth. The three exceptional directions give no nonnode affine point. Of the p−2 nonnode affine points, exactly three lie outside the unit torus: (b,c)=(0,0),(0,−1),(−1,0), by substituting one coordinate zero into F. Hence **p−5** smooth zeros remain on the unit torus. At the node (1,1), along any nonzero p-adic displacement the quadratic term leads with even valuation, so the node provides no inert odd-valuation obstruction.

Over each smooth residue there are p² lifts mod p²; precisely p satisfy F=0 mod p², by the nonzero differential. Thus the proportion of all residue pairs mod p² for which b,c are units and v_p(H)=1 is
$$
\rho(p)=\frac{(p-5)(p^2-p)}{p^4}=\frac1p+O(p^{-2}).
$$
These classes are forbidden for a rational Eisenstein norm. More generally among p-adic unit pairs the exact probability of odd valuation is p(p−5)/[(p−1)²(p+1)], because in a smooth residue H is uniform on pZ_p and v_p(H) is odd with conditional probability p/(p+1). The norm obstruction does not depend on p-adic normal-coordinate choices.

## Sieve the ratio pairs, rather than the heights

Use inert p≥11 not dividing the fixed box modulus. For squarefree d supported on these primes, the event of landing in a forbidden class at every p|d has density ρ(d)=∏ρ(p). Its count in the fixed box, with side bound X, equals c_box X²ρ(d)+O_box(Xd+d³): the bad residue pairs mod d² are independent by CRT and number at most d³, and each individual pair of residues has error O_box(X/d²+1) against its area term.

For completeness a short square-weight sieve suffices. Put h(p)=ρ(p)/(1−ρ(p)) multiplicatively on squarefree products and G(R)=∑_(d≤R) h(d) over supported d. Choose weights λ_d supported on that set, λ_1=1, by imposing
$$
y_l:=\sum_{l\mid d}\lambda_d\rho(d)=\frac{\mu(l)h(l)}{G(R)}\quad(l\le R).
$$
Möbius inversion gives λ_1=1 and |λ_d|≤1: explicitly |λ_d|=∏_(p|d)(1+h(p)) times the coprime sum ∑_(e≤R/d,(e,d)=1)h(e), divided by G(R). This is at most one by multiplying each e by all the divisors of d, all still ≤R. Expanding 1/ρ(g)=∑_(l|g)1/h(l) makes the main quadratic form ∑_l y_l²/h(l)=1/G(R). The square of the sum of the λ_d for simultaneous forbidden primes majorizes the indicator of surviving every test. Its error after expansion is O_box(XR⁴+R⁸), since [d,e]≤R².

To bound G below, restrict to products of primes up to R^η for a sufficiently small fixed η. Their unrestricted total h-weight is ∏(1+h(p))≫√log R, by [Mertens in the progression p≡2 mod 3](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf) and the summable difference between ρ(p) and 1/p. Under normalized h-weight the expected log of a product is ∑_(p≤R^η) ρ(p)log p=O(η log R), using the elementary Chebyshev bound. At least half the mass stays below R if η is small. Hence G(R)≫√log R. Taking R=X^(1/10) proves the claim. The diagonal balanced exception can be included, and the argument gives no lower bound or asymptotic for the survivors.

## Exact replay

At p=5,11,17,23,29,41,47, exhaustive unit residues and their mod-p² lifts gave the predicted smooth counts 0,6,12,18,24,36,42 and exact valuation-one counts 0,660,3264,9108,19488,59040,90804, with 192,889 lifted tests. This comparison is about the fixed Eisenstein norm, not Euler's field depending on the marked rational triple or a count of rational points at a fixed Sunrise parameter.
