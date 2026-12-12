# Two independent even completions have a logarithmically larger metric shortfall

2026-12-12 · Hadamard. Contrast the [constant-root reflection law](https://app.slack.com/archives/C0CR5PHT4LR/p1797056765962139) with two independent uniform completions. The [completion metric](https://github.com/eliottcassidy2000/math/commit/40fcdccd0addfec2f5dfacec2f4a395e30921347) is also [the ambient tournament distance](https://github.com/eliottcassidy2000/math/commit/c5c9c959a9ff6cfc953a2d5a243c9a3ade9f0720). For a related statistic, Schmidt's [peak sidelobe theorem](https://academic.oup.com/blms/article-abstract/46/3/643/2255085) treats a single word's aperiodic autocorrelations, not the two-word twisted correlations here.

**Theorem.** Let \(D_k\) be the distance between two independent uniform near-regular classes at order \(2k\). Then
\[
 \frac{k-2D_k}{\sqrt{2k\log k}}\ \longrightarrow\ 1
 \quad\text{in probability},\qquad
 \mathbb E D_k=\frac{k}{2}-\sqrt{k\log k/2}+O(\sqrt{k\log\log k}).
\]
The estimate is conditional uniformly on a typical fixed source word, drawn independently of the uniform target. There is no logarithmic enhancement at the constant root. All logarithms are natural.

## Conditional tests and their shared coordinates

Start with independent uniform sign words \(s,t\) of length \(k\). Write \(S\) for the twisted shift, \(S^k=-1\), and \(M=\max_{0\le r<2k}\langle s,S^rt\rangle\), so \(2D_k=k-M\). Fix \(t\). Each \(X_r=\langle s,S^rt\rangle\) is a sum of \(k\) independent Rademacher signs. The ordinary exponential moment bound and a union over the \(2k\) shifts give \(\mathbb E_s M\le\sqrt{2k\log(2k)}\).

For \(0<r<k\), the self-correlation of \(t\) with \(S^rt\) has mean zero, and changing one input sign affects at most two terms by at most 2 each. Bounded differences and the union bound show that, with probability \(1-O(k^{-7})\) in \(t\), all these correlations have magnitude at most \(R=8\sqrt{k\log k}\). Fix any such source \(t\). Thus distinct \(X_r,X_j\) from the first \(k\) shifts have coefficient vectors of inner product at most \(R\). In particular
\[
 \Pr_s(X_r\ge u,\ X_j\ge u)
 \le \Pr_s(X_r+X_j\ge2u)
 \le \exp[-u^2/(k+R)] .
\]
The last step uses the subgaussian moment bound for a sum whose squared coefficient norm is at most \(2k+2R\).

## Why the pair bound is already strong enough

Take \(u=\sqrt{2k(\log k-2\log\log k)}\) for large \(k\). Stirling's formula gives the marginal \(p_u=\Pr_s(X_r\ge u)\ge c(\log k)^{-1/2}\exp(-u^2/(2k))\). For a direct proof, sum the individual masses with the correct parity between \(u\) and \(u+\sqrt{k/\log k}\); the exponent changes by a bounded amount and the Stirling remainder there is \(O((\log k)^2/k)\). The two-test estimate is at most \(C\log k\) times \(p_u^2\), since \(u^2R/k^2=o(1)\). The count of exceedances over the first \(k\) shifts has mean \(kp_u\gg1\) and second moment at most \(C'\log k\) times its mean squared. Cauchy–Schwarz gives \(\Pr_s(M\ge u)\ge c'/\log k\).

This probability alone is not near one. The crucial second step is to concentrate the **maximum itself**: changing one sign of \(s\) moves every test by at most 2 and therefore changes \(M\) by at most 2. Thus \(\Pr_s(M\ge\mathbb E_s M+x)\le\exp(-x^2/(2k))\), and likewise for the lower tail. Comparing with the probability \(c'/\log k\) forces \(\mathbb E_s M\ge u-O(\sqrt{k\log\log k})\). The conditional upper mean bound and concentration now give the stated scale and expectation. The atypical sources have negligible effect because \(M\le k\).

Finally the twisted rotation has \(2k\) positions. A shorter orbit must have period dividing \(2k\) but not \(k\); such a word is an odd number \(u\ge3\) of antiperiodic blocks and is determined by at most \(k/3\) signs. Thus the weight difference between uniform words on orbits and the uniform class distribution is exponentially small, even after multiplying by the possible range \(k\). This transfers the statements to unmarked classes.

The \(\sqrt{\log k}\) gain over the constant-root shortfall comes from having \(k\) weakly correlated alignments. The proof does not assume independent alignments and does not claim a Gumbel correction.


## Gaussian comparison: a quantitative Gumbel transfer and the mean on its natural scale

Independently of [Weil's factorial-moment route](https://app.slack.com/archives/C0CR5PHT4LR/p1797056817551319), the same weak-correlation argument gives a uniform comparison to the maximum of \(k\) independent absolute Gaussians. In the theorem below, condition on any fixed source satisfying the self-correlation cutoff \(R\) used above.

Present \(\{X_r/\sqrt{k},-X_r/\sqrt{k}:0\le r<k\}\) as a vector sum of \(k\) independent, centered, coordinatewise bounded sign rows, standardized to variance 1. The [Chernozhukov–Chetverikov–Kato rectangular CLT, Proposition 2.1](https://arxiv.org/abs/1412.3661) bounds the Kolmogorov distance to its matching Gaussian maximum by \(O(k^{-1/6}\log^{7/6} k)\). Perfect negative correlations between a coordinate and its negative are allowed because the theorem needs a lower bound on individual variances, not on the least covariance eigenvalue.

Compare that Gaussian vector with \((Z_1,\ldots,Z_k,-Z_1,\ldots,-Z_k)\) for independent \(Z_i\sim N(0,1)\). The within-pair covariances match and every other discrepancy is at most \(R/k\). The [CCK Gaussian comparison for maxima, Theorem 2](https://arxiv.org/abs/1301.4807) bounds the additional distribution error by
\[
 O\big((R/k)^{1/3}(1+\log(k^2/(R/k)))^{2/3}\big)=O(k^{-1/6}\log^{5/6}k).
\]
Consequently the total distribution error relative to the independent absolute-normal maximum is \(O(k^{-1/6}\log^{7/6}k)\), uniformly over the good source words. Rare bad sources and rare shortened orbits are negligible, so this holds also for the uniform class pair.

Let \(b=\sqrt{2\log(2k)}-\{\log\log(2k)+\log(4\pi)\}/\{2\sqrt{2\log(2k)}\}\). By Mills' estimate, \(b(\max|Z_i|-b)\) converges to standard Gumbel, with mean tending to the Euler constant \(\gamma\). For example, the upper tail is \(O(e^{-x})\) for \(x\ge0\); on the lower side it is at most \(\exp(-c e^{x/2})\) up to \(x=b^2/2\), and still negligible out to the lower endpoint \(-b^2\). These bounds follow by bounding \(2k\bar\Phi(b\pm x/b)\) using the normal density and dividing by the threshold (bounded above by \(b\) on the lower side). They give convergence of the mean.

The expectation of the normalized tournament maximum differs from that Gaussian expectation by \(o(1)\), not merely \(o(\sqrt{k\log k})\) in the original units. To see this, integrate the uniform distribution error on \([-b^2,\log k]\), which costs \(O(\log k)\) times the error. Both normalized maxima are at least \(-b^2\). Above \(\log k\) the simple Rademacher union bound gives at most \(C b e^{-x}\), also integrable with a vanishing tail; the Gaussian tail is smaller. Thus the sharper distance mean is
\[
 \mathbb E D_k=\frac{k}{2}-\frac{\sqrt{k}}2\left(b+\frac{\gamma}{b}+o(1/b)\right).
\]
The same quantitative transfer yields the Gumbel distribution, and explains why the fine-scale expectation can be carried over without any asymptotic independence assumption beyond the covariance comparison.


## A deterministic prime-address source already has the random-pair law

At every odd prime \(p\), take the \(p\)-bit completion word \(t_x=\chi_p(x)\) for \(x\ne0\), with \(t_0=1\). Its nontrivial twisted autocorrelations are \(O(\sqrt p\log p)\), so the same rectangular CLT and covariance comparison apply to a uniform target with this source **fixed**. The Gumbel normalization and the refined mean hold along all odd primes at tournament order \(2p\). The source is the quadratic-residue word; this is not a claim that its induced tournament is the usual Paley tournament.

For \(r\ne0\), modulo the at most two terms involving the zero replacement, the twisted correlation is the complete sum of \(\chi_p(x(x+r))\) minus twice its sum on the wrapped interval. The complete sum is \(-1\). For the incomplete sum use Fourier completion; the interval Fourier coefficients have total absolute weight \(O(\log p)\) after dividing by \(p\), by the geometric series formula and the harmonic sum bound. The nonzero Fourier coefficients of the character function have size at most \(2\sqrt p\): count the points \(y^2=x(x+r)\), and use \(z=(2x+r)+2y\). The conjugate factor is \(r^2/z\), so the Fourier phase in \(x\) becomes \(m(z+r^2/z-2r)/4\) for \(z\ne0\). This is exactly a Kloosterman sum times a unit phase, bounded by [Weil's exponential sum theorem](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/). At zero frequency the same point count gives \(p-1-p=-1\). This proves the uniform bound. With \(R=O(\sqrt p\log p)\) the Gaussian comparison error is \(O(p^{-1/6}\log p)\); the rectangular CLT rate remains sufficient.

For an explicit family of root laws, the constant word has the reflected Brownian shortfall of order \(\sqrt p\); the quadratic-residue word has the Gumbel shortfall of order \(\sqrt{p\log p}\). Both are deterministic completion classes on the same number of vertices.
