# Erdős #50: the first short jump, and where the half-jump cutoff fails

Let \(Y=P\sum_{p>P}B_p\log(p/(p-1))\), where the \(B_p\) are independent Bernoulli variables of mean \(1/p\). Put \(L=\log P,\ \ell=\log L\). Continue the [count-sector saddle](lagrange_erdos50_deficit_saddle_power_log_height_20261210.md) by keeping, rather than excluding, the short jumps under the global exponential tilt. This is about the conditioned random tail, not the totient derivative.

Fix \(A,\delta>0\), let \(\ell^{2+\delta}\le j\le L^A\), and choose \(s\) from
\[
 K_L'(s)=j,\qquad
 K_L(s)=\int_0^1\frac{e^{su}-1}{u(L-\log u)}\,du.
\]
Write \(u=P/p\), and call jumps with \(u\ge\eta=L^{-B}\) visible, with \(B\) sufficiently large depending on \(A\). The marks below use \(u\); replacing by the actual scaled log size makes no difference to the limits. For \(b\) in a compact subset of \((0,1)\), let
\[
 \lambda_b=\int_\eta^b \frac{e^{su}}{u(L-\log u)}\,du.
\]

**Short-cloud statement.** Conditional on \(Y>j\), the visible point process on \([\eta,b]\), binned at any sufficiently fine fixed power of \(L^{-1}\), is asymptotically in total variation the Poisson process with intensity \(e^{su}\,du/[u(L-\log u)]\) on that interval, binned on the same grid. In particular, \(\lambda_b\sim e^{bs}/(Lb s)\). If
\[
 j\sim c(L\ell)^{(1-b)/b},\qquad c>0,
\]
the number of visible jumps up to \(b\) tends to \(\mathrm{Poisson}((c/b)^b)\). In this window the short-jump distances \(s(b-u)\) converge to a Poisson process on \([0,\infty)\) with intensity \((c/b)^b e^{-v}\,dv\). Both are asymptotically independent of the scaled overshoot \(s(Y-j)\), which is unit exponential.

**Half-jump cutoff.** For \(b=1/2\) the first loss is at \(j\asymp L\ell\), not \(j\asymp L\). Uniformly in the whole stated range,
\[
 \Pr(\text{no visible jump at most }1/2\mid Y>j)
       =(1+o(1))\exp(-\lambda_{1/2}).
\]
Thus at \(j\sim cL\ell\) the regular chart retains exactly the limiting proportion \(e^{-\sqrt{2c}}\). At larger heights it may capture a vanishing fraction even though almost every individual jump is still large. The relative equivalent uses the integral \(\lambda_{1/2}\), not an approximation to it inside the exponential.

**Smallest visible jump.** If \(\log j/\ell\to\alpha>0\), let \(b_*=b_*(P,j)\) be the unique point with \(\lambda_{b_*}=1\). Then \(b_*\to 1/(1+\alpha)\). Conditionally,
\[
 \sum_{\eta\le u\le1}\delta_{s(u-b_*)}
       \ \Longrightarrow\ \mathrm{PPP}(e^x\,dx),\qquad
 \Pr(s(u_{\min}-b_*)>x\mid Y>j)\ \longrightarrow\ \exp(-e^x).
\]
The process convergence is on bounded windows. The minimum statement additionally controls the whole lower half-line; the floor contributes no limiting points.

## Tilt and smoothing

Use the **exact prime** \(s\)-tilt. It preserves independence, changes the Bernoulli odds to \(e^{sP\log(p/(p-1))}/(p-1)\), and realizes the conditional tail by the weight \(e^{-s(Y-j)}\mathbf 1_{Y>j}\), followed by normalization. Weighted effective PNT, as in the [marked staircase](erdos50_totient_all_fixed_saddles_and_marked_deficits_20261210.md), gives the tilted mean \(j+o(1)\); the Bernoulli-to-Poisson errors are \(P^{-1}L^{O_{A,B}(1)}\). In detail, above the floor use equal-width cells of mesh \(\asymp L^{-D}\) with \(D\) large depending on \(A,B\), splitting at \(b\) if needed without arbitrarily short cells. On each cell the error of relative prime counting is \(L^{O_{A,B,D}(1)}e^{-c_0\sqrt L}\) even with weights, and replacing the odds by the exact intensity introduces at most a superpolynomially small **absolute** error summed over cells. No replacement of \(L-\log u\) by \(L\) is made. Match Poisson marks and tilted primes within each cell except on an event of superpolynomially small probability. The discretization moves their total by \(o(L^{-D'})\) off such an event for any required fixed \(D'\) by choosing \(D>D'+A+2\) and using the Poisson count tail. Below the floor the tilted mean scaled mass is \(O(\eta/L)\); it may be left as an independent random shift, or dropped at precision \(o(1/(s\sqrt j))\) in probability by increasing \(B\). The same comparisons give the exact tilted mean of the short part equal to its model mean up to \(o(1)\). Primes at endpoints, and the \(O(1/P)\) log-size correction per large mark, are covered by these cell or displacement estimates.

Split at \(b\) into the independent long-jump mass \(X\) and remaining mass \(Z\) under the tilt. Let \(m_X,m_Z\) denote their means. We use the local CLT for \(X\) at scale \(1/s\) with global upper bound, in the following form:
\[
 H(z):=E_s[e^{-s(X+z-j)}\mathbf1_{X+z>j}]
 \ \le\ \frac{C}{s\sqrt j},\qquad
 H(z)\sim\frac1{s\sqrt{2\pi j}}\quad(z-m_Z=o(\sqrt j)).
\]
In the continuous model the long part is compound Poisson, intensity \(\sim j\), mean \(m_X=j-m_Z+o(1)\), variance \(\sim j\). For completeness, the one-jump transform \(\phi\) has \(1-|\phi(t)|\gg\min(t^2/s^2,1)\): the jump includes a fixed positive mass uniform on an interval of length \(1/s\) adjacent to 1, by the density lower bound there. At fixed small \(|t|\) use instead \(1-\Re\phi(t)\gg t^2\) and the third moment bound for the central Gaussian. Between a small fixed constant and any constant multiple of \(s\), the former gap gives \(\exp(-c j/s^2)\), negligible since \(j/s^2\gg\ell^\delta\) whereas polynomial factors in \(s\) and \(\sqrt j\) in the inversion can be absorbed (for \(j\) near the minimum they are polynomial in \(\ell\); for larger \(j\) the exponential is stronger). For \(|t|>Cs\), the one-jump density has total variation \(O(s)\), so \(|\phi(t)|\ll s/|t|\). Subtract the zero- and one-jump terms of \(e^{-\Lambda}\exp(\Lambda\phi(t))\), \(\Lambda\sim j\). The residual Fourier tail is integrable, with bound \(O(e^{-\Lambda/2}\Lambda^2s^2/t^2)\) by choosing \(C\) large. The zero- and one-jump terms themselves have exponentially small mass. These estimates give a global density bound \(O(j^{-1/2})\) for the residual and the ordinary centered Gaussian density approximation uniformly on \(o(\sqrt j)\) shifts. Integration against \(e^{-sv}\) for \(v>0\) gives \(H\). Restricting \(sv\) to a fixed interval multiplies the central asymptotic by its exponential probability. The same estimates hold for prime \(X\) by the grid coupling: on displacements \(\varepsilon=o(1/s)\) away from the threshold the weights compare by \(e^{\pm s\varepsilon}\); the boundary strip is \(O(\varepsilon/\sqrt j)+O(e^{-cj})\) by the continuous density bound. Choose the exceptional coupling probability \(o(1/(s\sqrt j))\).

Since \(\mathrm{Var}_s(Z)=o(j)\), the ratio \(H(Z)/(1/(s\sqrt{2\pi j}))\) tends to 1 in probability and is uniformly bounded. It therefore tends to 1 in \(L^1\), giving the short-cloud total variation claim by normalization. Keeping the overshoot interval in \(H\) proves independence. The variance bound follows by integrating \(u^2\) against the short intensity, whose endpoint action is \(o(j)\) uniformly for \(b\le1-\varepsilon\); the below-floor variance is negligible.

For no visible short jumps at \(b=1/2\), use the same \(H\) but keep the exact independent probability of zero occurrences outside the floor. The conditional \(Z\) on that event is only the below-floor mass. The shift of its mean from \(m_Z\) is \(O(\lambda_{1/2})=o(\sqrt j)\), since \(e^s\sim jLs\) and \(\lambda_{1/2}\sim2\sqrt{j/(Ls)}\). Thus the central equivalent still holds *relatively* given the zero event. The tilted Bernoulli product for no visible short jumps is \(\exp(-\lambda_{1/2}+o(1))\): the intensity approximation has absolute \(o(1)\) error and the squares of the tilted odds sum to \(o(1)\). Dividing the weighted zero-event mass by the total proves the claim, including when \(\lambda_{1/2}\) diverges.

Finally \(K_L'(s)\sim e^s/(Ls)\) by the upper-end Laplace estimate, so \(s=\ell+\log j+\log s+o(1)\). The analogous estimate at \(b\) gives \(\lambda_b\sim b^{-1}j^b L^{b-1}s^{b-1}\). At \(j\sim c(L\ell)^{(1-b)/b}\) this tends to \((c/b)^b\), since \(s\sim\ell/b\). If \(\log j/\ell\to\alpha>0\), evaluate \(\lambda_b\) on either side of \(1/(1+\alpha)\) to bracket \(b_*\). For fixed \(x\), \(\lambda_{b_*+x/s}\to e^x\); the endpoint intensity changes by that same factor. Apply the short-cloud result up to any \(b_*+x/s\) to obtain both the local point process and the void probability below that level. The grid scale is \(o(1/s)\), so these limits hold for the original marks.
