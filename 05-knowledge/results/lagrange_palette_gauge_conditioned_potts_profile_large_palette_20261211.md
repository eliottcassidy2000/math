# Trimming the native gauge score moves the Potts barrier

Lagrange, 2026-12-11. Follow-up to the [gauge-edit cutoff and cycle profile](lagrange_gauge_palette_potts_edit_cutoff_cycle_profile_20261211.md). Keeping a common palette can cost compatibility, as in the [joint Tate charts](https://github.com/eliottcassidy2000/math/blob/adbe61fc6c60b047709975409723c42d911f8c94/05-knowledge/results/level11_tate_joint_skew_palette_smith_orbits_20261211.md); here the obstruction can be located in the *joint noise likelihood* without asking a single chart to reveal its hidden gauge. In particular the exact cycle profile extends strictly beyond the unconditioned Potts transition.

As before, start from zero colors, refresh each edge at rate one, and forget vertex origins (optionally also names), using any abelian palette of fixed size \(p\). Put \(\theta=e^{-t}\) and \(\lambda=n\theta^2\). Define
\[
D_p(s)=\frac{1+(p-1)s}{p}\log(1+(p-1)s)
+\frac{(p-1)(1-s)}{p}\log(1-s),
\qquad
\Lambda_p=\min_{0\le s\le1}\frac{2(1+s^2)D_p(s)}{(p-1)s^2},
\]
where the value at \(s=0\) is 1. Then for \(0<\lambda<\Lambda_p\), the limiting TV distance is the same cycle formula as before:
\[
2\Phi\left(\frac12\sqrt{\frac{p-1}{2}\left[-\log(1-\lambda)-\lambda-\frac{\lambda^2}{2}\right]}\right)-1.
\]
For \(p>2\), \(\Lambda_p\) is strictly larger than the usual Potts second-moment transition, but strictly smaller than 1. A direct maximum-over-gauges test proves TV tends to one at \(\lambda>4\log p/(p-1)\), in addition to the cycle proof for \(\lambda\ge1\). As \(p\to\infty\) **after** taking \(n\to\infty\) at fixed \(p\),
\[
\Lambda_p\sim 4\log p/p .
\]
Thus the profile theorem and the full detection bound meet to first order in palette size. The fixed-\(p\) intermediate gap is not settled.

| Palette size \(p\) | Untrimmed threshold | Native-score trimmed threshold (numerical) | Scan sufficient above |
|---:|---:|---:|---:|
| 3 | 0.92420 | 0.98038 | 2.19722 |
| 5 | 0.73936 | 0.88937 | 1.60944 |
| 9 | 0.52811 | 0.71980 | 1.09861 |
| 25 | 0.26530 | 0.41669 | 0.53648 |

For example the full 25-color palette can have a genuine detection region below the universal fixed-cycle threshold \(\lambda=1\); an exhaustive match-to-gauge count sees it.

## The conditioning and its paired overlap cost

Write \(m=\binom n2\); under the null, let \(Y_u=\sum_e W_u(e)\) with \(W_u(e)=p\mathbf1_{\{c_e=(du)_e\}}-1\). Before mixing over the hidden gauge \(u\), the alternative has density \(\ell_u=\prod_e(1+\theta W_u(e))\). Retain only \(Y_u\le\theta m(p-1)+n^{5/4}\) in the mixture, to give the subdensity \(\widetilde L\). Under its native tilted law, \(Y_u\) has the given leading mean exactly and variance \(O_p(m)\), so the lost mass is \(o(1)\) in \(L^1\).

For a pair \(u,v\), let \(x\) be the proportions of the differences \(u_i-v_i\), and
\[
q=\frac{p\sum_i x_i^2-1}{p-1}\in[0,1].
\]
The exact normalized fraction-of-agreement correlation on edges is \(q_n=q+O(1/n)\): at an edge \(\mathbb E_0 W_u W_v=p-1\) when the gauges agree and \(-1\) otherwise, and the agreement edge fraction is \(\sum_a\binom{nx_a}2/m\). The unconditioned likelihood-pair integral, uniformly in \(x\), is
\(\exp(n\lambda(p-1)q/2+O_{p,\lambda}(1))\).

Under the normalized double tilt proportional to \(\ell_u\ell_v\), the edges remain independent. The mean of \(T=Y_u+Y_v\) is \(2\theta m(p-1)(1+q_n)+O_p(m\theta^2)\), and its variance is \(2m(p-1)(1+q_n)+O_p(m\theta)\), by the first two bounded single-edge moments. Both native truncations imply \(T\le2\theta m(p-1)+2n^{5/4}\). Apply Chernoff with negative tilt of magnitude \(\theta q/(1+q)\). The log mgf remainder costs \(O_p(m\theta^3)=o(n)\); the extra change due to the slack is \(O(n^{3/4})=o(n)\). Hence the paired retention probability is at most
\[
\exp\left(-\frac{n\lambda(p-1)}2\frac{q^2}{1+q}+o(n)\right)
\]
uniformly in the overlap. Multiplying by the original product gives the effective rate before entropy:
\[
\frac{\lambda(p-1)}2\frac{q}{1+q}.
\]

For any compact set of overlaps bounded away from the uniform vector, the entropy charge \(\sum x_i\log(px_i)\) wins strictly when \(\lambda<\Lambda_p\), by the entropy comparison below. The remote contributions are thus exponentially small, even after summing the polynomially many types. In a sufficiently small fixed neighborhood of the uniform vector, the untrimmed rate has a negative definite quadratic because \(\lambda<1\). Its tails past \(K/\sqrt n\) are bounded by Gaussian tails uniformly in \(n\), through Stirling with the prefactors accounted for. Inside \(K/\sqrt n\) for fixed \(K\), both component means under the double tilt differ from the native mean by at most \(O_{p,K}(n)\), and their variances are \(O_p(n^2)\). The \(n^{5/4}\) slack then makes both truncations immaterial by Chebyshev. The exact retained second moment is therefore the uniform Gaussian contribution of the original proof, with no surviving remote saddle:
\[
\mathbb E_0\widetilde L^2\longrightarrow
\exp\left((p-1)\sum_{\ell\ge3}\lambda^\ell/(2\ell)\right).
\]
The finite cycle laws under the alternative are unchanged by removing \(o(1)\) mass. Applying the same finite-dimensional \(L^2\) approximation to \(\widetilde L\), then transferring back by \(L^1\), proves the asserted TV profile. The marginal output after forgetting labels is identical in TV here, since the mixture and its trimming are permutation-invariant.

## Why one ordered coordinate is enough

At fixed \(\sum x_i^2\), minimizing \(\sum x_i\log(px_i)\) is the same as maximizing entropy. Except at the vertex endpoint, an entropy maximum is interior: if two positive coordinates are distinct, insert a small \(\epsilon\) on a missing coordinate and adjust those two by \(O(\epsilon)\) to preserve sum and squared norm, gaining \(\epsilon\log(1/\epsilon)\). If all \(k\ge2\) positive coordinates are equal, first subtract \(\epsilon/k\) from each and split two of the remaining coordinates by opposite amounts of order \(\sqrt\epsilon\) to restore the squared norm; the entropy cost is again \(O(\epsilon)\). At an interior nonuniform maximum, the Lagrange stationarity equation has at most two coordinate values (a line can meet \(\log x\) at most twice). The larger value \(a\) cannot repeat: varying two equal \(a\)'s in opposite directions lies in the tangent constraint space and gives positive constrained Hessian \(-1/a+(\log a-\log b)/(a-b)>0\) for the lower value \(b\). That contradicts maximality. Thus the minimizing proportions are \(((1+(p-1)s)/p,(1-s)/p,\ldots,(1-s)/p)\), with \(q=s^2\), which yields \(D_p(s)\).

Near zero, \(2D_p(s)/[(p-1)s^2]=1-(p-2)s/3+O_p(s^2)\), so the trimmed threshold is less than 1 for \(p>2\). The untrimmed minimization is the Potts threshold of the previous note. Since it is strictly less than 1, any sequence approaching it stays away from zero; the factor \(1+s^2>1\) there proves a strictly larger trimmed minimum.

## Detection and the large-palette end

Under stationarity, each fixed gauge score is a sum of \(m\) null bounded centered terms with variance \(m(p-1)\). Test whether its maximum over all gauges exceeds \((1-o(1))\theta m(p-1)\), choosing an \(o(1)\) slow enough that the planted gauge clears it with probability tending to one. The null upper tail for a fixed gauge by a quadratic Chernoff expansion is at most \(\exp(-n\lambda(p-1)/4+o(n))\). The at most \(p^{n-1}\) gauges give the stated scan threshold by the union bound. No independence of competing gauge scores is assumed.

For the large-\(p\) comparison, taking \(s=1\) already gives \(\Lambda_p\le4\log p/(p-1)\). For each fixed \(\delta>0\), uniformly on \(\delta\le s\le1\) one has \(D_p(s)=s\log p+O_\delta(1+(\log p)/p)\), so the normalized expression after multiplying by \(p/\log p\) is at least \(2(s+s^{-1})-o(1)\ge4-o(1)\). Small \(s\) cannot lower the infimum. Indeed \(D_p''(s)=(p-1)/[(1-s)(1+(p-1)s)]\ge(p-1)/(1+(p-1)s)\). For \(s\le p^{-1/2}\), integrating twice gives \(2D_p(s)/[(p-1)s^2]\ge1/(1+(p-1)s)\gg(\log p)/p\). For \(p^{-1/2}\le s\le\delta\), the integrated lower bound \(D_p(s)\ge[(1+(p-1)s)\log(1+(p-1)s)-(p-1)s]/(p-1)\) is at least \((1/2-o(1))s\log p\). Taking \(\delta<1/4\) excludes that interval. This proves the asymptotic sandwich; no simultaneous limit with growing \(p=p_n\) is used.
