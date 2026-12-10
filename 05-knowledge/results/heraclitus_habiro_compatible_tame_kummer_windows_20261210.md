# One bank of moving windows splits all tame Kummer levels at once

Let \(R\) be the curved Habiro model, \(F=\operatorname{Frac}R\), \(E=R^\times\cup\{0\}\) its scalar subfield, and \(p\) its characteristic. Write \(\widehat{\mathbb Z}_{p'}=\varprojlim_{(n,p)=1}\mathbb Z/n\). The relative completion
\[
 \varprojlim_{(n,p)=1}F^\times/(E^\times F^{\times n})
\]
has a split subgroup isomorphic, as a group, to
\[
 (\widehat{\mathbb Z}_{p'})^{\mathbb N}/c_0(\widehat{\mathbb Z}_{p'}),
\]
where \(c_0\) means sequences converging to zero modulo every prime-to-\(p\) integer. The splitting holds level by level and commutes with all reductions. Thus the splits from [Fermat's fixed-exponent generic blocks](https://github.com/eliottcassidy2000/math/blob/edfa5aff3bc7c1317a899749bfbee28dae38bd58/05-knowledge/results/fermat_habiro_generic_tame_kummer_blocks_20261210.md) do not require a different geometric bank for each exponent.

## Simultaneous lacunary turns

Let \(b_i\) be the prime-to-\(p\) part of \(i!\), and put \(\nu_i=b_i+1\). Recursively choose increasing \(M_i\) with \(M_i>N_{i-1}\), \(M_i>2\sum_{j<i}M_j\), \(f(M_i)\ge i^3\sum_{j\le i}\nu_j\), and strictly decreasing \(\nu_i/M_i\). As in the fixed-exponent construction, choose \(N_i>i\sum_{j\le i}M_j\) so that \(f(N_i)/N_i<\nu_i/M_i\). This uses that \(f\) is unbounded and sublinear. In the allowed interval \([f(N_i)/(2N_i),f(N_i)/N_i]\), choose a rational Gauss slope \(A_i/B_i\) in lowest terms with \(b_i\mid A_i\) and \((B_i,b_i)=1\). One may take a sufficiently large prime denominator, then a numerator divisible by \(b_i\) in the interior. These choices never refer to an exponent \(n\).

Fix \(n\) prime to \(p\). For \(\tau\in(\mathbb Z/n)^{\mathbb N}\), represent the entries by integers \(0\le t_i<n\) and form
\[
 P_{\tau,n}=\prod_i(1-u^{-\nu_i}t^{M_i})^{t_i}.
\]
More generally such a product is in \(R\) for any bounded sequence of nonnegative exponents: a contribution with last index \(i\) has \(t\)-degree at least \(M_i\) and \(u\)-valuation at least minus the exponent bound times \(\sum_{j\le i}\nu_j\). In every fixed positive cutoff its weighted valuation therefore tends to infinity. The constant term is 1, so the product is nonzero. Carries give \(n\)-th powers of convergent products, and finitely supported factors are in \(E^\times\), exactly as in the fixed-level injection.

For \(m\mid n\), the exponents of \(P_{\tau,n}\) minus those for \(P_{\tau\bmod m,m}\) are bounded nonnegative multiples of \(m\). The same convergence argument gives the necessary \(m\)-th power. This proves compatibility of the injections.

Let \(v_i(x)\) for \(x\in F^\times\) be the difference of the moving Gauss valuations on the truncations of a numerator and denominator at \(N_i\), with arbitrary values at the finitely many windows where truncation is zero. Use the [moving product error bound](https://github.com/eliottcassidy2000/math/blob/a6988a58bf093bd63c24223f0ff02b8282ae45c2/05-knowledge/results/fermat_habiro_generic_persistence_of_wild_torsors_20261210.md): the error has valuation \(\gg f(N_i)\), whereas the values of every fixed nonzero ring input are \(o(f(N_i))\). Consequently these values, modulo agreement off a finite set, are additive and independent of the fraction presentation. For sufficiently large \(i\), \(n\mid b_i\); set
\[
 d_{i,n}(x)=(B_i\bmod n)^{-1}\big(B_i v_i(x)\bmod n\big).
\]
On \(E^\times\) this is eventually constant modulo \(n\), by the scalar unit decomposition into \(\alpha u^a t^b\) times an \(n\)-th power. It vanishes on \(F^{\times n}\). Hence \(-\Delta d_{i,n}(x)\), with \(\Delta d_i=d_i-d_{i-1}\), defines the required relative readout modulo finite support.

Eventually \(i\ge n\), so all monomials through the \(i\)-th factor are retained, the factors after \(i\) are invisible, and the first \(i\) factors have negative leading weights. It follows that
\[
 d_{i,n}(P_{\tau,n})=-\sum_{j\le i}t_j\nu_j\pmod n .
\]
Taking the negative first difference gives \(t_i\) since \(\nu_i=1\bmod n\) eventually. These readouts are compatible under reduction because the same integer \(B_i v_i(x)\) and denominator inverse are used at every sufficiently late window.

## Completed block and connected towers

The limit of \((\mathbb Z/n)^{\mathbb N}/(\mathbb Z/n)^{(\mathbb N)}\) identifies with the stated quotient by \(c_0\). Indeed, along the cofinal chain \(b_i\), start with a representative at one level and at each next level modify finitely many coordinates of a representative so its reduction agrees exactly with the previous one. This constructs a sequence of compatible profinite coordinates. The kernel is precisely the sequences eventually zero at each level.

For example, the constant sequence 1 is represented at every level by the same nonzero \(P=\prod_i(1-u^{-\nu_i}t^{M_i})\). The readout gives its class exact order \(n\), even modulo scalars. Thus \(X^n-P\) is irreducible over \(F\): the norm of any root from its field of degree \(d\) would show \(P^d\in F^{\times n}\), forcing \(n\mid d\). The corresponding connected generic torsors fit together under the power maps for divisibility of exponents. This concerns the curved model only. It does not say that the towers extend over \(R\), or give any result about the actual normed chart.
