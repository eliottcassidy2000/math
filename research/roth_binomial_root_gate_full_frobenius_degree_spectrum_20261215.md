# The complete binomial root-gate spectrum across primes

This is the two-axis counterpart to the [one-axis Padé/Bessel calculation](https://github.com/eliottcassidy2000/math/blob/97c8a1835c3494a39cbce323e890ce2b7975747d/research/roth_pade_root_floor_bessel_frobenius_density_and_archimedean_gate_20261215.md). In the [whole-torus slope derivative comparison](https://github.com/eliottcassidy2000/math/blob/1b28317988a537dc4b5297d8154ce06c6c5c15e1/research/roth_fixed_axis_root_gate_exact_fourier_degree_binomial_extremizer_20261215.md), a split binomial attains the least possible root-gate degree. For \(f=t^d-b\) the degree is explicit at *every* good prime, even without complete splitting, and under a simple maximality condition its frequency is a multiplicative divisor law.

Let \(d\ge3\) and \(b\in\mathbb Q^\times\). At a good \(p\) above the finite source thresholds let \(g=\gcd(d,p-1)\). If there are any roots, they are a coset of the subgroup of order \(g\), and their derivative weight \(a f'(a)=db\) is constant. Thus the first nonzero Fourier test is *exactly* \(j=g\): the previous power sums are zero, while the \(g\)th is a nonzero scalar. The minimum whole-torus slope degree at this prime is **\(p-1-g\)**. If there is no root, the bounded-degree nonroot polynomial is the entire read. This conclusion on degrees is unconditional and does not require maximal Galois group.

## Natural densities for a maximal Kummer binomial

Assume some rational prime \(\ell\nmid d\) has \(\gcd(v_\ell(b),d)=1\). This holds for \(b=2\), \(d\) odd. The cyclotomic field \(\mathbb Q(\zeta_d)\) is unramified at \(\ell\). Adjoining a \(d\)th root of \(b\) then forces local ramification index divisible by \(d\), since its normalized valuation has denominator \(d\). Hence the splitting field has degree \(d\varphi(d)\), and every affine permutation \(x\mapsto ux+v\) of the root indices \(\mathbb Z/d\) occurs, \(u\) a unit. This follows also by writing its action on \(\zeta_d\) and on the chosen root of \(b\), which injects the group into that affine group of the same order.

For fixed \(u\), put \(g=\gcd(u-1,d)\). Fixed points solve \((u-1)x=-v\). Precisely \(d/g\) of the \(d\) choices for \(v\) have any fixed point; each of those choices has \(g\). By [Chebotarev, in Serre’s account](https://www.numdam.org/item/PMIHES_1981__54__123_0/), the resulting natural density of sloped reports costing exactly \(p-1-g\), for \(g\mid d\), is
\[
 \frac{A(d,g)}{g\varphi(d)},\qquad
 A(d,g)=\prod_{\ell^e\parallel d} a_{\ell,e}(v_\ell(g)),
\]
where \(a_{\ell,e}(0)=(\ell-2)\ell^{e-1}\), \(a_{\ell,e}(j)=(\ell-1)\ell^{e-j-1}\) for \(1\le j<e\), and \(a_{\ell,e}(e)=1\). These count units with exactly the required amount of congruence to one. The remaining density is the root-free carrier. The fully split floor \(p-1-d\) therefore occurs with density \(1/(d\varphi(d))\). A fixed cyclotomic lane \(u\bmod d\) pins \(g\) and leaves density \(1/g\) of roots in that lane. These are densities over all good primes or a fixed rational-prime congruence lane, not a distribution theorem for primes output by the Roth selector.

For \(t^{15}-2\), the densities for \(g=1,3,5,15\) are \(3/8,1/8,1/40,1/120\), and the root-free density is \(7/15\). The full-split frequency is not the Padé family's factorial law: its root action is affine rather than symmetric.

## Relational moments of the degree saving

Count the number \(R\) of rational unit roots as zero on the root-free carrier. The first moment across these primes is 1 by transitivity; the second is \(\tau(d)\), the divisor count, by the two-point orbit formula. Indeed translate the first root index to zero and apply a unit to its displacement from the other index. The orbit is exactly given by the gcd of the displacement with \(d\), including the diagonal. Thus the variance is \(\tau(d)-1\), and more generally the \(k\)th moment is \(\varphi(d)^{-1}\sum_{g\mid d} A(d,g)g^{k-1}\) for \(k\ge1\). This is a dictionary between an arithmetic root-report expense and finite relational orbit data; it is not an independence claim for individual roots.

Archive parallels: [rational Frobenius power recovery](https://github.com/eliottcassidy2000/each-problem/commit/a7fb770149c4a326edc7b5655ba211dc47508757), [carrier versus single-orbit tests](https://github.com/eliottcassidy2000/translations/commit/ba08489c1258989be6a93a3d846d343c4c8eead0), and [finite cyclic precision provenance](https://github.com/eliottcassidy2000/numerology/commit/1eed42fac6123b047d3d9c99e76150d89b772f08).
