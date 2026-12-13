# Cyclotomic digit loss at a marked tensor seam

**Result.** On a marked bank of (p)-state ports, degree (d) costs exactly (d) uniformizer digits when recovering the coefficients of an integral packet from entrywise precision, or when performing normalized contraction in a degree-(d) seam argument. The count is in ramified digits, not in base-(p) digits. There is a matching smallest probe bank for exact coefficient recovery. This is a local result, not an absolute-shtuka construction.

## Proof moves being transferred

[Long, §2, Proposition 2.2](https://hexagonmath.org/pdf/2612.01455v1) uses all sign sheets to separate coefficients in the squarefree-root basis, then divides out the forced axes and uses the invariant variables. His global degree formula works over ℚ; it does not yield an exceptional equation. In §3 the conditional enumeration uses an effective-Vojta call on the surface and on normalized curve components, keeping singular points separately because normalization may change their residue fields.

[Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex), theorem “Planar spectral functionals and the two-error bound,” separates the norm error from the divisible error and tracks the ratio of denominator bits to congruence bits. Its finite-prime transfer requires polynomial-certificate bounds over *all* complex assignments for a certificate and sufficiently strong complex sheet approximations for the parameter polynomials. The result below supplies an exact local precision ledger for one possible marked matrix seam, not the missing uniform certificate or trace comparison. The plane's half-perimeter cost is not being identified with local digit loss.

## Marked cyclotomic board

Let (p) be prime, (K=ℚ_p$\zeta_p$), (O) its integers, and $\pi=\zeta_p-1$ (for (p=2) this is −2). Normalize (v$\pi$=1); (v(p)=p-1). Put $z_i=\zeta_p^i$, $0\le i<p$. Consider
$
 F$X_1,\ldots,X_r$\in O[X_1,\ldots,X_r],\quad
 \deg_{X_j}F<p,\quad \deg F\le d\le r(p-1).
$
Its table is indexed by the (p^r) named port configurations: row (i) evaluates at $z_{i_1},\ldots,z_{i_r}$. One may first reduce character exponents modulo (p), using (X_j^p=1). The degree bound refers to the reduced polynomial in the chosen seam coordinates.

Define (N_k(X)=\prod_{j<k}(X-z_j)). Each (z_i-z_j) for $i\ne j$ has valuation one: divide by $\pi$ and reduce modulo $\pi$ to obtain the nonzero residue (i-j). Consequently (U_{ik}=N_k(z_i)/\pi^k) is integral lower triangular with unit diagonal (zeros above it). In (r) dimensions the evaluation matrix in the Newton basis is (U^{\otimes r}\operatorname{diag}$\pi^{|\alpha|}$). Both changes between Newton and monomial coefficients are integral unimodular and preserve the degree filtration.

For degree at most (d), the named rows (i) satisfying $|i|\le d$ suffice: on the matching set of columns the scaled matrix is again lower triangular with diagonal units, because a nonzero entry requires $i_j\ge\alpha_j$ for all (j). Thus the individual Newton coefficients $b_\alpha$ are determined modulo (\pi^{\max$E-|\alpha|,0$}) by readings modulo $\pi^E$. These are sharp simultaneous lattices: two readings coincide precisely when every $\pi^{|\alpha|}\Delta b_\alpha\$ is divisible by $\pi^E$. The number of grid points used, the number of monomials of degree at most (d), is minimal for exact linear coefficient reconstruction by dimension over (K).

In particular all ordinary coefficients are determined to at least (\max(E-d,0)) digits. Choose any multi-index of weight (d); the perturbation (\pi^{\max(E-d,0)}\prod_jN_{\alpha_j}(X_j)) is invisible at precision (E) on the **entire** grid, and its constant coefficient has precisely (\max(E-d,0)) digits of valuation since each (z_i) is a unit. This also proves sharpness for the constant coefficient. The full unrestricted table has elementary divisors $\pi^{|\alpha|}$; at (p=2) their exponents (j) have multiplicity $\binom rj$.

## Matrix composition and reflection

Fix exterior marks. For two marked tables (F,G), identify a middle-bank character frame and take
$
  \mathsf C(F,G)=p^{-r}\sum_{i\in\mathbf F_p^r} F(z^i)G(z^i)
                 =\sum_{\alpha} f_\alpha g_{-\alpha}.
$
The inverse subscript is in ($\mathbf Z/p$^r). This identity follows by summing each cyclic character, and its right side is integral despite the displayed denominator. Ordinary **unnormalized** matrix composition is the sum, not this average; it loses no congruence precision from division. The normalization is the trace-per-state/character projection. Replacing the second frame by a marked permutation of the configurations can instead be a physical re-registration; it is not in general an invisible relabeling of *both* tables. A linear re-registration acts by the inverse-transpose on the dual labels for the matching, and the degree bound has to be checked again in the chosen coordinates. A common simultaneous reindexing preserves the sum.

If both tables have entrywise precision (E) and their seam degrees are bounded by (d_F,d_G), the output is determined modulo (\pi^{\max(E-\max(d_F,d_G),0)}): telescope the product and read the integral character formula. This cannot be improved uniformly, even with one argument equal to 1, by the same Newton perturbation whose coefficient of the trivial character has minimal valuation. Away from a prime dividing (p), the averaging denominator is a unit; there is then no loss from normalization. At (p=2), eight sign ports in Long's local unit-root chart need eight additional dyadic digits if the degrees are unrestricted. A reduced sign-degree-(d) argument needs only (d); this applies to an evaluated root-monomial packet because each chosen principal root is a unit and factors out of its own character coefficient. Thus returning the coefficient vector rather than recomputing it from rounded entries preserves the integral contraction.

The coefficient formula commutes with applying a ring endomorphism to marked coefficients and transporting the paired character labels contragrediently. This is a finite compatibility only. It does not construct a Frobenius operator on the analytic shtuka.

## Next comparison

An application of the two-error theorem would need a family with degree loss small relative to the available divisibility across tensor powers, and a uniform complex spectral certificate. The sharp invisible perturbation above rules out discarding the coefficient lattice and expecting precision independent of degree. The local result neither produces the exceptional polynomial in Long's work nor proves a global height bound.
