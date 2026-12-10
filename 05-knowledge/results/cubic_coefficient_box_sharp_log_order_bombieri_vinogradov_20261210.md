# Everywhere-locally onto cubic triples have sharp box order \(B^3/\log B\)

2026-12-10. Closes the logarithmic gap between [Gauss's upper sieve](harmonic_ternary_cubic_local_universality_euler_product_20261210.md) and [Euler's split-prime binning lower bound](https://github.com/eliottcassidy2000/math/commit/e258ce477a6af2beaa55f50eef4801d55d7bf795). The result counts coefficient triples, not global representations for a fixed form.

**Theorem.** For positive ordered coefficient triples \((a,b,c)\in[1,B]^3\) such that \(ax^3+by^3+cz^3\) is onto \(\mathbf Z_p\) at every prime \(p\), the count is \(\asymp B^3/\log B\). The lower bound holds even with Haar output at **both** \(p=2\) and \(p=3\), and distinct coefficients. The upper bound is the cited Selberg sieve. Here is an unconditional lower construction using [Bombieri's mean value theorem](https://doi.org/10.1112/S0025579300005313).

## The three coefficient addresses

Fix \(\delta=1/20\) and a sufficiently small fixed \(\eta>0\). Use three bins for split primes \(p\equiv1\bmod3,\ p\ge13,\ p\le B^\eta\), giving disjoint squarefree products \(d_i\) with \(D=d_1d_2d_3\le B^\delta\). Independently use three bins for odd inert primes \(p\equiv2\bmod3,\ p\le B^\eta\) giving disjoint squarefree products \(n_i\) with \(N=n_1n_2n_3\le B^\delta\). Choose the coefficients
\[
 a_i=g_i d_i n_i q_i,\qquad (g_1,g_2,g_3)=(1,6,36),
\]
where each \(q_i\equiv2\bmod3\) is a large distinct prime in \((U_i/2,U_i]\), \(U_i=B/(g_i d_i n_i)\). These primes are larger than \(B^\eta\), so the complete addresses are recovered from the coefficients and there is no multiplicity. The fixed factors \(g_i\) make the valuations exactly \((0,1,2)\) at both 2 and 3. Cubing preserves Haar on the units within their image cosets; the [shifted Fourier clock](mixed_power_fourier_clocks_and_dyadic_square_exception_20261210.md) then proves Haar output at those primes, not just surjectivity.

For each \(p\mid d_i\), require that the ratio of the other two coefficients be a cube mod \(p\). The admissible reduced residue triples \((q_1,q_2,q_3)\) mod \(3D\) number exactly
\[
 \frac{\varphi(3D)^3}{8\cdot 3^{\omega(D)}}.
\]
At 3 there is one of two possible unit classes per \(q_i\); at a split prime each \(q_i\) is free, but the ratio of the other two ranges over one fixed cubic coset, a fraction \(1/3\). The units contributed by \(g_i,d_i,n_i\) only translate the cubic cosets. These are joint ratio constraints, not two separate cubic-residue constraints.

Local coverage follows as follows. Every inert prime above 3 has at least one unit coefficient, and cubing is a permutation mod \(p\); unit roots lift, including a nonsingular representation for the zero residue by using two unit coefficients. Indeed the inert factors are disjoint and the large primes distinct, so at most one coefficient is nonunit there. At split primes \(p\ge13\), there are at least two unit coefficients. For a nonzero residue, the binary affine diagonal cubic has a point over \(\mathbf F_p\): its smooth projective completion has at least \(p+1-2\sqrt p>3\) points by [Hasse](https://geodesic.mathdoc.fr/item/JRAM_1936__175_149968/), with at most three at infinity. At residue zero, a cubic ratio gives a nonzero binary solution whenever one coefficient is nonunit; when all are units, Hasse applied to the homogeneous ternary cubic gives a nonzero solution. All these are nonsingular for the affine polynomial and lift. The prime 7 never divides a coefficient. Mod 7 each rail has \(\{0,\pm a_i\}\); three such sets cover all residues by [Cauchy–Davenport](https://doi.org/10.1112/jlms/s1-10.37.30). Zero has a nontrivial solution: cancel a repeated sign class, or use \(1+2-3=0\) when all three classes occur. Hence 7 also lifts.

## Keep virtually all harmonic split mass after the prime distribution test

Write \(\Delta(X,\ell)=\max_{y\le X,\ (r,\ell)=1}|\vartheta(y;\ell,r)-y/\varphi(\ell)|\), with \(\vartheta\) over primes. Take dyadic \(X\) covering the range from \(B^{1-2\delta}/72\) through \(2B\), so each \(U_i\) can use a scale \(X\in[U_i,2U_i]\). Say \(D\) is bad if at any of these scales \(\Delta(X,3D)>\tau X/\varphi(3D)\), with \(\tau=1/100\). Since \(3D\le3B^\delta\ll X^{1/2}/(\log X)^A\) with room for any fixed required log exponent, Bombieri–Vinogradov gives, at each scale and then jointly,
\[
 \sum_{D\ \mathrm{bad}}\frac1D
 \ll_\tau \sum_X X^{-1}\sum_{\ell\le3B^\delta}\Delta(X,\ell)
 \ll_A (\log B)^{1-A}.
\]
The inequality uses \(\varphi(3D)\le3D\); using \(\vartheta\) instead of \(\psi\) costs at most \(O(B^\delta X^{1/2}\log^2 X)\) over these moduli, harmless here. For a good \(D\) each allowed reduced class supplies \(\gg U_i/(\varphi(3D)\log B)\) candidate primes in \((U_i/2,U_i]\) by subtracting the endpoint estimates. Counts tend uniformly to infinity, so excluding the two already used primes costs at most a fixed factor. Summing all the admissible residue triples, the construction for fixed bin addresses yields
\[
 \gg \frac{B^3}{(\log B)^3}\frac{3^{-\omega(D)}}{D N}.
\]

In the split bins the weighted Euler product before truncation is \(\prod_{p\ {\rm split}\le B^\eta}(1+1/p)\asymp(\log B)^{1/2}\): each selected prime pays \(1/(3p)\) but has three destinations. In the normalized product measure the mean \(\log D\) is at most \(\sum_{p\le B^\eta}\log p/p\ll\eta\log B\), so choosing \(\eta\) sufficiently small lets Markov keep at least half the product below \(B^\delta\). For any fixed product \(D\), its summed split weight over the \(3^{\omega(D)}\) colorings is just \(1/D\). Thus discarding all bad moduli removes at most the negligible harmonic mass just bounded. For inert bins the product is \(\prod_{2<p\le B^\eta,\ p\ {\rm inert}}(1+3/p)\asymp(\log B)^{3/2}\), and the same normalized mean argument keeps a positive fraction at \(N\le B^\delta\). These Euler product estimates are the ordinary fixed progression Mertens estimates.

Multiply these two harmonic masses into the address count, giving \(B^3(\log B)^{1/2+3/2-3}=B^3/\log B\), as required. The key efficiency is that the residue-vector comparison costs one trit per split prime, exactly compensated by the three coefficient destinations in the harmonic ledger.
