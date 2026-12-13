# Cyclotomic digit loss at a marked tensor seam

On a marked bank of $p$-state ports, degree $d$ costs exactly $d$ uniformizer digits in the worst case, both for integral coefficient recovery and for normalized contraction with a degree-$d$ seam argument. A smallest bank of exact named probes attains the reconstruction bound. This is a local theorem, not a construction of an absolute shtuka.

## Proof moves being transferred

[Long, §2, Proposition 2.2](https://hexagonmath.org/pdf/2612.01455v1) separates squarefree-root coefficients by all sign characters, then removes the factor from the repeated-entry axes and descends to invariant variables. His degree formula does not produce an exceptional equation. In §3 the conditional enumeration uses prescribed-constant effective Vojta calls on the surface and on normalized curve components, retaining singular points separately to avoid assuming their residue fields are unchanged upon lifting.

[Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) separates the real norm error from the divisible error and tracks the ratio of denominator bits to congruence bits. Its finite-prime transfer requires uniform polynomial certificates over complex assignments and very accurate approximation on complex sheets of its parameter space. The local result below supplies a precision ledger for one marked matrix seam, not those complex certificates or the trace comparison. Plane half-perimeter cost is not the same invariant as digit loss.

## Marked cyclotomic bank

Let $p$ be prime, $K=\mathbb Q_p(\zeta_p)$, $O$ its integers and $\pi=\zeta_p-1$ (so $\pi=-2$ for $p=2$). Normalize $v(\pi)=1$, so $v(p)=p-1$. Write $z_i=\zeta_p^i$ for $0\le i<p$. Let $F\in O[X_1,\ldots,X_r]$ have individual degrees below $p$ and total degree at most $d\le r(p-1)$. Its entry at named configuration $i$ is the value at $(z_{i_1},\ldots,z_{i_r})$. One may first reduce modulo $X_j^p-1$; the degree bound is on the reduced polynomial in the chosen frame.

Put $N_k(X)=\prod_{j<k}(X-z_j)$. Every nonzero difference $z_i-z_j$ has valuation one: after dividing by $\pi$ its residue is $i-j\ne0$ in $\mathbf F_p$. Thus $U_{ik}=N_k(z_i)/\pi^k$ is lower triangular with unit diagonal. With columns indexed by multi-indices $\alpha$, the evaluation matrix in the product Newton basis is
$$
U^{\otimes r}\operatorname{diag}(\pi^{|\alpha|}).
$$
The Newton and monomial bases are related by an integral unimodular change preserving total degree.

For degree at most $d$, restrict rows and columns to weight at most $d$. The scaled matrix is still lower triangular with unit diagonal, since a nonzero entry requires $i_j\ge\alpha_j$ in every coordinate. Thus with readings modulo $\pi^E$, the coefficient of Newton basis vector $\alpha$ is determined modulo $\pi^{\max(E-|\alpha|,0)}$. The full uncertainty lattice is exactly this one: two readings agree if and only if every scaled coefficient difference is divisible by $\pi^E$. The lower-ideal bank has as many readings as there are monomials of degree at most $d$, minimal by linear dimension over $K$. For full degree, the elementary divisors are $\pi^{|\alpha|}$, with multiplicities the coefficients of $(1+t+\cdots+t^{p-1})^r$.

All ordinary coefficients therefore have at least $\max(E-d,0)$ digits of precision. This is optimal even for the constant coefficient: take a multi-index of weight $d$ and perturb by $\pi^{\max(E-d,0)}\prod_jN_{\alpha_j}(X_j)$. Every one of the full grid readings is unchanged modulo $\pi^E$; the constant coefficient of the perturbation has exactly the asserted valuation, since every $z_i$ is a unit.

## Normalized contraction, registration and Frobenius

For each fixed pair of exterior marks, identify a middle-bank frame, and write $f_\alpha,g_\alpha$ for the reduced ordinary coefficients. Orthogonality of the cyclic characters gives
$$
\mathsf C(F,G)=p^{-r}\sum_{i\in\mathbf F_p^r}F(z^i)G(z^i)
             =\sum_{\alpha\in(\mathbf Z/p)^r}f_\alpha g_{-\alpha}.
$$
The right side is integral despite the displayed denominator. Ordinary **unnormalized** matrix multiplication does not divide by $p^r$ and loses no precision from division. A common simultaneous reindexing preserves the sum. Re-registering only the second bank changes the pairing of the character labels (for an invertible linear frame change, dual labels transport contragrediently); check degree after this registration, since changing coordinates can change the reduced degree. The coefficient operation commutes with ring endomorphisms on marked coefficients and compatible transport of the paired labels. This is a finite compatibility, not a Frobenius operator on an analytic shtuka.

If both evaluation tables are known modulo $\pi^E$ and their reduced seam degrees are $d_F,d_G$, the output is determined modulo $\pi^{\max(E-\max(d_F,d_G),0)}$. Indeed, telescope the product in the integral character formula and use the coefficient precision bound for each error. This cannot be improved uniformly, even when the other argument is 1: the invisible perturbation above changes the trivial character by exactly the claimed valuation. At a prime not dividing $p$, there is no loss from the averaging denominator.

In Long's local dyadic unit-root chart, the degree-eight unrestricted sign packet can therefore cost eight bits; restricting one seam argument to degree $d$ caps the corresponding loss at $d$. The principal roots multiply their respective sign coefficients by units, so they do not change this precision count. Keeping the coefficient vector, instead of recovering it from rounded evaluations, makes the contraction visibly integral. This does not bypass the [fixed-ratio local–global obstruction](https://github.com/eliottcassidy2000/each-problem/blob/e7e42891c47761203c9464c5d54a80baa4330938/problems/magic-square-of-squares/fixed-ratio-local-global-obstruction.md): the [eight-to-one quotient there](https://github.com/eliottcassidy2000/translations/blob/dc13eace0b5f06fc0c3ca46826daa507bb9b65c7/magic-square-of-squares/edge-roots-partner-and-elliptic-cover.md) also requires the square test on the folded parameter, and its whole deck group is not a Boolean sign cube.

**Next comparison:** A use of the two-error theorem would need a family whose seam degree loss is small relative to available congruence precision across tensor powers, *and* a uniform complex spectral certificate. The sharp invisible perturbation rules out a direct precision-independent transfer from rounded tables alone.
