# The sparse two-cube constructor has an exact adelic obstruction
December 10, 2026. The [sparse shifted-cube decoder](shifted_power_haar_exact_sparse_digit_constructor_20261210.md) represents every \(3\)-adic target using at most two coordinates of \(x^3+3y^3+9z^3\). The [distinct-hit result](positive_power_sum_distinct_hits_dominant_slot_bound_20261210.md) gives real exponent \(2/3\) in each fixed ternary class. At other primes, however, the two-slot restriction leaves a genuine local condition, even though the unrestricted three-slot form passes every modulus.

Let \(\mathcal B=\{\ell:\ell\equiv1\bmod3,\ 3\text{ is not a cube mod }\ell\}\). The profinite closure of the nonnegative integer two-slot image is exactly
\[
 \prod_{\ell\notin\mathcal B}\mathbb Z_\ell
 \ \times\
 \prod_{\ell\in\mathcal B}
       \bigl(\{0\}\cup\{t\in\mathbb Z_\ell:v_\ell(t)\equiv0\bmod3\}\bigr).
\]
For example \(7\bmod49\) is impossible, though every \(3\)-adic target passes. The set of positive integers passing the entire profinite test has size asymptotic to a positive constant times \(X/(\log X)^{1/3}\), whereas the actual number of positive hits is \(X^{2/3+o(1)}\). The remaining Archimedean gap is therefore polynomial, not just the local loss.

## The same local image for all three choices away from 3

Fix a pair of distinct coefficients \(a,b\in\{1,3,9\}\). At \(\ell=2\) or \(\ell\equiv2\bmod3\), cubes permute the field and \(\ell\ne3\), so any target can be represented mod \(\ell\) with one input fixed to 1 and a unit derivative there. Thus all targets lift.

For \(\ell\equiv1\bmod3,\ \ell\ge13\), and nonzero \(t\bmod\ell\), the projective curve \(aX^3+bY^3=tZ^3\) is a smooth plane cubic. The [Hasse–Weil bound](https://math.mit.edu/~poonen/papers/Qpoints.pdf#page=220) leaves an affine point after deleting at most three infinity points. At an affine point at least one derivative is nonzero, so every unit target is attained. For \(\ell=7\) cubes are \(0,\pm1\); the coefficients have three distinct nonzero cube classes, and each pair gives all residues, directly from \(0,\pm a,\pm b,\pm(a+b),\pm(a-b)\).

At \(\ell\equiv1\bmod3\), a nonzero zero solution exists exactly when \(-b/a\) is a cube, equivalently when 3 is a cube, independent of the pair. In that case it lifts the whole zero residue class. Otherwise every representation of a multiple of \(\ell\) requires both inputs divisible by \(\ell\); divide by \(\ell^3\) and repeat. Conversely scaling a unit representation supplies every valuation divisible by three, proving the claimed local image.

Thus for a given profinite target satisfying the displayed condition, choose the pair that works at 3 by the sparse decoder. The **same pair** works at every other prime because their images are identical there. For any finite modulus one can combine the input residues of that pair by CRT, and then use nonnegative representatives. This establishes the exact closure, not just a necessary family of local tests.

## How many integers pass that full local test?

The bad primes are exactly the unramified primes for which \(T^3-3\) is irreducible: if \(\ell\equiv2\bmod3\) it always has a root. By Eisenstein and the nonsquare discriminant \(-243\), the splitting field has group \(S_3\). Its 3-cycles have proportion \(1/3\), so [Chebotarev](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1996d/cheb.pdf#page=15) gives that density for \(\mathcal B\). In particular its divergent reciprocal sum makes the displayed closure Haar-null.

Let \(f(n)\) indicate that all \(\ell\in\mathcal B\) have \(v_\ell(n)\equiv0\bmod3\). This is nonnegative multiplicative, bounded by 1, and has prime mean \(2/3\) by Chebotarev. The [Wirsing formula as stated in Banks–Güloğlu–Vaughan](https://www.impan.pl/shop/en/publication/transaction/download/product/82016#page=17) gives
\[
 \sum_{n\le X}f(n)\sim
 \frac{e^{-2\gamma/3}}{\Gamma(2/3)}\frac{X}{\log X}
 \prod_{\ell\le X}\left(\sum_{j\ge0}f(\ell^j)/\ell^j\right).
\]
The product is the usual Mertens product times
\(\prod_{\ell\in\mathcal B,\,\ell\le X}(1-\ell^{-1})/(1-\ell^{-3})\).
The [Mertens theorem for Chebotarev sets](https://arxiv.org/abs/2103.14747) makes the latter a positive constant times \((\log X)^{-1/3}\), giving the asserted asymptotic. This isolates two different losses: a prime-dependent logarithmic local sieve from deleting a slot, then the much larger real two-variable budget.
