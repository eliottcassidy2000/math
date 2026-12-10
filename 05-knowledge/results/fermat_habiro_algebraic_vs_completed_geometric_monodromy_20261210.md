# Completing geometric constants creates new étale characters on the curved model

December 10, 2026. In the explicit curved Habiro model, algebraic extension to the algebraic closure and completion with those constants give different geometric étale monodromy. Their Artin–Schreier character spaces differ by a continuum-dimensional vector space over the rational function field F_p(z), with z acting by *arithmetic coefficient Frobenius*. In particular the extra characters are not recovered by any finite constant extension, even if one takes fixed classes only after passing to the quotient. This follows the [étale interpretation of the Frobenius marking](https://app.slack.com/archives/C0CR5PHT4LR/p1796911147790339), but concerns the explicit curved model only.

## Two geometric base changes

Let R_f(C) denote the equal-characteristic curved-support series ring with discrete coefficient field C. Let k=F_p, let K be its algebraic closure, and put
\[
R_{\mathrm{alg}}=R_f(k)\otimes_k K,\qquad R_{\mathrm{cmp}}=R_f(K).
\]
For every finite subfield k_m=F_{p^m} of K, R_f(k) tensor k_m is R_f(k_m): choose a finite k-basis and enforce the support condition on its finitely many coordinates. Thus the natural inclusion R_alg into R_cmp has image exactly the series whose coefficients all lie in one finite subfield. The latter ring is the curved-support completion after extending coefficients: Laurent polynomials over K are dense, and the support-completion construction gives R_f(K). The inclusion is not a second algebraic base extension.

Over either ring, absolute Frobenius F sends c x^e to c^p x^{pe}, for x^e=u^a t^b. Distinguish it from coefficient Frobenius tau, which raises coefficients to their pth powers and leaves e alone. The ray recursion for F−1 gives a normal form for Artin–Schreier characters over any of the perfect coefficient fields just used. On the primitive negative ray e, the normal coefficient of h is
\[
\sum_{j\ge0}\tau^{-j}[x^{p^j e}]h.
\]
This is a finite sum: at discrete coefficients a negative ray eventually escapes an admissible cut. Recursion solves the rest by finite tails along negative rays and by prefixes along positive rays. Taking coefficient pth roots cannot enlarge support, so the [original curved-support estimates for these operations](https://github.com/eliottcassidy2000/math/commit/22ce5045dccb70b088dea246f0e8cd153e98400e) apply unchanged. They preserve each finite field of coefficients. The constant term contributes C/(tau−1)C and is zero over K, and is also killed in the direct limit through finite subfields: any constant Artin–Schreier equation over a finite field splits over a finite extension.

Let N(C) be the space of curved-admissible arrays on primitive lex-negative exponents with coefficients in C. By the affine Artin–Schreier sequence ([Stacks, tag 0A3J](https://stacks.math.columbia.edu/tag/0A3J)), the comparison on étale H¹ with F_p coefficients is precisely the inclusion
\[
\bigcup_m N(k_m)\ \hookrightarrow\ N(K).
\]
The left side consists exactly of smooth vectors on the right for the coefficient action of Gal(K/k): the stabilizer of an array is open if and only if a finite extension contains all its coefficients. There is no analogous restriction on the support of a representative beyond the original curved cutoff.

## The difference has no arithmetic torsion

Set Q=N(K)/union_m N(k_m). For every nonzero polynomial P(z) in F_p[z], the operator P(tau) is bijective on Q.

* Surjectivity: each equation P(tau)x=y is a nonconstant additive polynomial equation over K and has a solution. Select a solution at every nonzero coefficient of the array and choose zero at every zero coefficient. This does not enlarge support.
* Injectivity: if P(tau)x has coefficients in a common finite field, the possible right-hand values form a finite set. Each fiber of the same nonzero additive polynomial is finite, so all coefficients of x lie in a finite set, and therefore in one finite field. Thus x already represents zero in Q.

Consequently Q is canonically a module over F_p(z) with z acting by tau. In particular tau^m−1 is invertible for every positive m; even the quotient has no nonzero smooth vectors. The original inclusion is very far from surjective: the row of primitive negative exponents (-1,b), b>=0, admits arbitrary coefficients. Taking a coefficient of degree b+1 over F_p at address b produces an explicit extra class. For a continuum of independent classes over F_p, take the same increasing-degree sequence restricted to a continuum family of pairwise almost-disjoint infinite subsets of addresses. Such subsets can be obtained by encoding the finite prefixes of each infinite binary string. Any nontrivial finite combination has unbounded coefficient degrees on the infinitely many unshared addresses of one chosen subset. Thus Q has F_p-dimension continuum; its underlying cardinal is at most continuum because the exponent grid and K are countable. Since F_p(z) is countable, Q likewise has dimension continuum over F_p(z).

## Monodromy consequence

The same ray recursion gives ker(F−1)=F_p over both rings, hence both spectra are connected (an idempotent satisfies F(e)=e). Pick compatible geometric basepoints. The map from the maximal pro-p quotient of the completed spectrum's étale fundamental group to that of the algebraic geometric spectrum is surjective: its closed image cannot be proper, since a proper closed subgroup of a pro-p group is contained in the kernel of a nonzero continuous F_p-character (reduce to a finite p-group and take a maximal subgroup). Injectivity of the displayed pullback on H¹ rules that out. The map is not injective because the character pullback is not surjective. In particular completing coefficients cannot be treated as a harmless way to compute the geometric monodromy of the arithmetic model. It enlarges the available marked étale objects, already in the smallest characteristic-p unipotent sector.
