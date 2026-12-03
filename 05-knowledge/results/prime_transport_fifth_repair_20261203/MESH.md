# Any fixed power mesh detects failure of the golden GRH

**PROVED for the specified golden Hecke factor.** Let \(L\), \(\Psi\), \(R\), \(\beta_*\) and \(E_\sigma\) be as in [the fifth-sample calculation](FIFTH.md). Fix an unbounded locally finite mesh \(1=x_1<x_2<\cdots\) with \(x_{j+1}-x_j\ll x_j^{1-\delta}\) for some fixed \(\delta>0\). Put
\[
  \Delta_j=R(x_{j+1})-R(x_j),\qquad
  V(\sigma)=\sum_j x_j^{1-\sigma}|\Delta_j|.
\]
Then \(V\) and sorted prime transport have the **same convergence abscissa** \(\beta_*\), and both diverge at \(1/2\). For \(x_j=j^k\) this holds for every fixed positive integer \(k\), including 3, 5 and 27. If GRH holds and the mesh has this spacing, \(\sum_{x_j\le X}(x_{j+1}-x_j)|R(x_j)|\ll\sqrt X\). Conversely even one of the two one-sided estimates
\[
   \pm\sum_{x_j\le X}(x_{j+1}-x_j)R(x_j)
       \ \le\ C_\epsilon X^{1/2+\epsilon}\qquad (\text{all }\epsilon>0)
\]
implies GRH for this factor. The sign is fixed independently of \(X\). These statements concern distinct positive and signed statistics. The one-sided implication also uses the previously established real positivity of the golden factor. [Positivity proof for this field](../golden_prime_seams_20261203/PRIME.md)

## Centering a cell gains a full mesh power in its signed Mellin transform

Write \(m_j=\Delta_j/(x_j^{-1}-x_{j+1}^{-1})\), and put \(m(t)=m_j\) on \([x_j,x_{j+1})\). It is the average of \(\Psi\) against \(t^{-2}dt\). Thus \(V(\sigma)\) is comparable, for each real \(\sigma\), to \(\int_1^\infty |m(t)|t^{-1-\sigma}dt\). The pointwise explicit-formula estimate \(\Psi(t)\ll_\eta t^{\beta_*+\eta}\) for every \(\eta>0\) suffices here; for \(\beta_*=1\) the elementary bound suffices. This estimate also follows in the needed dyadic first mean from the uniform local mean square in [FIFTH.md](FIFTH.md). Hence \(V(\sigma)<\infty\) for \(\sigma>\beta_*\).

On a complete cell beginning at \(a\), the identity \(\int(\Psi-m)t^{-2}dt=0\) lets us subtract \(a^{1-s}\) from \(t^{1-s}\) in the Mellin integral with weight \(t^{-1-s}\). Group complete cells by \(a\in[X,2X)\). Their union is contained in \([X,3X]\) for large \(X\). The factor removed by centering satisfies \(|t^{1-s}-a^{1-s}|\ll_K X^{1-\Re s-\delta}\) for \(s\) in a compact set \(K\). The integrals of \(|m|t^{-2}\) over these cells are bounded in total by those of \(|\Psi|t^{-2}\). Thus the series of **signed cell integrals** defines a holomorphic function on \(\Re s>\beta_*-\delta\), by a dyadic bound \(O_{K,\eta}(X^{\beta_*-\Re s-\delta+\eta})\). Absolute convergence of the integral of the pointwise absolute difference is a separate, weaker result proved in [FIFTH.md](FIFTH.md).

For \(\Re s>1\) the raw Mellin integral is \(-L'(s)/(sL(s))\). If \(V(u)<\infty\) for any \(u<\beta_*\), add the signed cell correction to the transform of \(m\). This extends the raw integral holomorphically throughout \(\Re s>\max(u,\beta_*-\delta,0)\), contradicting a zero to the right of this threshold. The supremum need not be attained. If \(V(1/2)<\infty\), the abscissa assertion first gives GRH. The correction now extends across each critical-line zero, while the transform of \(m\) is bounded up to the line by absolute convergence. A critical-line zero supplies the contradiction. The sorted cost has these same boundary facts by the [Euler-product transport theorem](../growing_abc_prime_repair_20261203/TRANSPORT.md).

## Ordinary samples and the rightmost zeros

Put \(d_j=x_{j+1}-x_j\), \(W(s)=\sum_j d_j R(x_j)x_j^{-s}\), and \(M(s)=\int_1^\infty R(t)t^{-s}dt\). For the centered kernel \(R(t)=\sum_{n\le t}\lambda(n)(1/n-1/t)-C\), direct integration initially gives
\[
 M(s)=\frac{-L'(s)}{s(s-1)L(s)}-\frac C{s-1}.
\]
The apparent singularity at 1 is removable by the choice of the centering constant. On \([X,3X]\), \(R'(t)=\Psi(t)t^{-2}\) almost everywhere. Integrating the difference from the left endpoint on each cell costs at most \((\max d_j)\int_X^{3X}|\Psi(t)|t^{-2}dt\ll_\eta X^{\beta_*-\delta+\eta}\). Replacing \(t^{-s}\) by \(x_j^{-s}\) incurs the same exponent after multiplication by \(X^{-\Re s}\), since \(|R(t)|\ll t^{\beta_*-1}\) by the absolutely summable smoothed zero expansion. It follows that \(W-M\) is holomorphic in \(\Re s>\max(0,\beta_*-\delta)\). On \(j^k\) one may replace the exact widths by \(kj^{k-1}\): the relative change is \(O(1/j)\), and the same dyadic estimate applies. When GRH holds the bound \(|R(t)|\ll t^{-1/2}\) directly gives the square-root estimate stated above.

Suppose instead that \(\beta_*>1/2\). Choose a zero \(\rho\) with \(\Re\rho>\max(1/2,\beta_*-\delta)\), then \(a\) strictly between that maximum and \(\Re\rho\). The sampled function has the pole at \(\rho\). With a one-sided bound and the corresponding sign, \(f(X)=C_a X^a\mp\sum_{x_j\le X}d_jR(x_j)\) can be made nonnegative on \([1,\infty)\). Its Mellin transform initially equals \(C_a/(s-a)\mp W(s)/s\). It has a pole at \(\rho\), yet is regular at every real \(s>a\), by real nonvanishing of \(L\) and the mesh correction. This contradicts Landau's real singularity theorem for Mellin transforms of nonnegative functions. The contradiction holds for either one-sided bound separately.

The earlier [density-based fifth-sampling argument](../growing_abc_prime_repair_20261203/HOLTZ.md) preserves *every* pole in a specified half-plane for cubes and fifth powers. Detecting a violation requires only a pole near the rightmost zero line. The gain here applies to an entire class of finer-relative meshes and any fixed power, even when an absolute half-plane protecting every individual off-line pole is unavailable. None of the arguments supplies the required arithmetic upper bound on the actual samples.
