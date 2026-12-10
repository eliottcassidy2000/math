# Signed frequency windows for mixed wild critical charts

December 10, 2026. [The tame signed-energy formula](https://github.com/eliottcassidy2000/math/commit/6d85a01eb65cfecb99ded44ce7103e63e8929aaa) extends exactly to wild critical orders by the same [bounded unit window](mixed_wild_critical_orders_finite_padic_image_20261210.md) that controls their support. At a wild prime the extra digits do not alter the geometric conductor exponent, but they can change or entirely cancel individual bands.

For odd \(p\), write \(I_e(m,A)=\int_{\mathbb Z_p}\exp(2\pi i A z^e/p^m)\,dz\) for unit frequency \(A\), with value 1 for \(m\le0\), and \(b=v_p(e)\). The one-slot recursion is
\[
I_e(m,A)=p^{-1}I_e(m-e,A)\quad(m>b+1).
\]
Indeed on a fixed unit residue class the \(e\)-th power is Haar-uniform on one additive coset mod \(p^{b+1}\): split the Teichmüller unit and use the principal-unit logarithm, whose power image is \(1+p^{b+1}\mathbb Z_p\). Multiplicative Haar on this coset is normalized additive Haar, since multiplication by its units preserves the additive measure. All unit contributions therefore vanish for \(m>b+1\); restriction to \(p\mathbb Z_p\) gives the recursion. The base cases for \(1\le r\le b+1\) are
\[
I_e(r,A)=\frac1p\left(1+\sum_{u\in\mathbb F_p^\times}\exp(2\pi i A\,\omega(u)^e/p^r)\right).
\]
In that range the value is constant on each input residue; the zero input residue contributes 1, since \(e\ge b+1\). Thus select the remainder \(r\in[b+2-e,b+1]\) congruent to \(m\bmod e\), reduce by powers of \(p^{-1}\), and use only a finite \(p^{b+1}\)-window on the frequency. The tame case \(b=0\) is the existing one-band formula.

## Signed chart bank

Let a chart \(i\) have center \(C_i\), signed weight \(w_i\), and independent Haar-input displacement \(\sum_j p^{d_{ij}}u_{ij}Z_{ij}^{e_{ij}}\), with unit \(u_{ij}\). Put \(B=1+\max_{ij}v_p(e_{ij})\), \(L=\operatorname{lcm}_{ij}(e_{ij})\), and \(\lambda_i=\sum_j1/e_{ij}\). For one sufficiently large initial depth \(n_0\) in a given class mod \(L\), define \(F_i(a)=\prod_j I_{e_{ij}}(n_0-d_{ij},a u_{ij})\), depending only on \(a\bmod p^B\). At \(n=n_0+qL\), the chart's transform at primitive \(a\) is
\[
e^{2\pi i a C_i/p^n}\,p^{-qL\lambda_i}F_i(a).
\]
Once \(n-B>v_p(C_i-C_j)\) for all unequal centers, the averaged squared magnitude is exactly
\[
\frac1{\varphi(p^B)}\sum_{a\in(\mathbb Z/p^B)^\times}\ \sum_C
\left|\sum_{i:C_i=C}w_i F_i(a)p^{-qL\lambda_i}\right|^2.
\]
To see this, sum each cross term over one residue class of frequencies modulo \(p^B\); its geometric-series phase is identically zero unless the centers agree mod \(p^{n-B}\). Thus only exact same-center interference survives. As in the tame case, group the finite vector of amplitudes by slope. The signed law has an \(L^2\) density exactly when every surviving slope on every conductor class is strictly larger than \(1/2\). This follows by multiplying the averaged energy by \(\varphi(p^n)\) and using Plancherel; equality diverges because the surviving squared leading coefficient is positive.

## A wild band that is exactly blind

For \(e=p^\alpha\) with \(\alpha\ge1\), the terminal band \(r=1\) vanishes identically: the nonzero residue map is a permutation and the complete character sum is zero. Every terminal band \(2\le r\le\alpha+1\) has nonzero single-slot coefficient for every primitive frequency. Indeed the Teichmüller sum is a sum of \(p\) distinct \(p^r\)-th roots whose exponents represent distinct mod-\(p\) residues. If it vanished, the exponent polynomial of degree \(<p^r\) would be divisible by \(\Phi_{p^r}(X)=\sum_{j=0}^{p-1} X^{j p^{r-1}}\); its coefficients would then repeat at every lift of a residue mod \(p^{r-1}\), contradicting distinctness already mod \(p\).

At \(p=3,e=3\), the three base remainders are \(0,1,2\), with values \(1,0,(1+2\cos(2\pi A/9))/3\). Thus the \(3^3\) scale can carry a second-digit phase and a complete missing band at the same time. This is a local critical-chart identity, not a prime-side cancellation theorem for GRH.
