# Erdős #50: a discrete Gaussian count at squared log-log height

Extend [the fixed-extra-jump transitions](erdos50_loglog_jump_phase_transitions_20261210.md). At \(j\asymp(\log\log P)^2\) several adjacent jump counts have comparable weight, not just the two mechanisms seen near the first transitions. The count has an actual lattice Gaussian profile. All statements concern the independent Bernoulli tail, not resolution of the derivative problem.

Put \(\lambda=1/\log P,\ell=\log\log P,\ Y=P T_P\). Uniformly for integers \(a\ell\le j\le C\ell^2\), for fixed \(a,C>0\), let \(t_0=\max(1,\lfloor j/\ell\rfloor)\). With a sufficiently large absolute multiple \(A\) of \(t_0+1\) as the upper bound on \(t\), one has
\[
 \Pr(Y>j)=(1+o(1))\sum_{1\le t\le A(t_0+1)}
          W_t^*,\qquad
 W_t^*=\frac{\lambda^{j+t} t^{j+t}}{((j+t)!)^2}
          \exp\left(t+\frac{t^2}{j+t}\right).
\]
The term \(W_t^*\) gives the probability contribution with exactly \(j+t\) jumps of size greater than \(1/2\), up to a negligible total error. When \(j=o(\ell^2)\) the extra factor \(\exp(t^2/(j+t))\) tends uniformly to 1 in the relevant range. At \(j\asymp\ell^2\) it cannot be omitted.

## Uniform simplex evaluation

Use the same cutoff \(\eta=e^{-4\ell}\) and exceptional displacement \(\sqrt\eta\) as in the linear-range note. Its moment inequality \(E R^j\ll j!\lambda\eta^j\) continues to make \(j\) or fewer active jumps negligible for \(j=O(\ell^2)\); the \(j!\) changes are dominated by \(e^{-4\ell j}\). The product-measure PNT and collision-index errors still beat \(\exp(-O_C(\ell^3))\) on the same grid, for all counts \(O_C(\ell^2+\ell\log\ell)\).

Let \(n=j+t,\ T=t+O(\sqrt\eta)\). For \(1\le t\le A(t_0+1)\) one has \(t/n=O(1/\ell)\) and \(t^2/n=O_C(1)\). The simplex in deficiencies has volume \((1+o(1))t^n/n!\). On its uniform probability space let \(V_0=T-\sum_iV_i\). Uniformly in this range, the log density on \(\max_i V_i\le1/2\) satisfies
\[
 \log \prod_i(1-V_i)^{-1}
   =T-V_0+\tfrac12\sum V_i^2+O\!\left(\sum V_i^3\right)
   =t+t^2/n+o_{\mathbb P}(1).
\]
Indeed the representation \(V_i=T E_i/\sum_{h=0}^n E_h\) by independent unit exponentials gives \(V_0=o_{\mathbb P}(1)\), \(\sum V_i^2=(2+o_{\mathbb P}(1))t^2/n\), and \(\sum V_i^3=o_{\mathbb P}(1)\).

For uniform integrability, on the event that \(S=\sum E_h\) is between \(n/2\) and \(2n\) and the maximal deficiency is at most \(1/2\), each \(E_i\le n/T\). Also \(\sum V_i^2\le(4T^2/n^2)\sum E_i^2\). For a fixed multiplier \(B\), the truncated one-exponential expectation of \(\exp(4B T^2 E_i^2/n^2)\) is at most \(1+O_B(T^2/n^2)\): over \(E_i\le n/T\) the exponent is \(o(1)E_i\), and the remainder after 1 is bounded by a constant times \((T^2/n^2)E_i^2 e^{E_i/2}\). The product expectation is \(O_{B,C}(1)\). Outside the stated \(S\) range the gamma tail is \(e^{-\Omega(n)}\), while on the good deficiency stratum the normalized product density is at most \(e^{O(t)}\). This proves convergence of its mean relative to \(e^{t+t^2/n}\).

If \(b\ge1\) jumps are below \(1/2\), their deficits consume at least \(b/2\). Apply the same **upper** density bound \(\ll_C e^{T'}\) to the remaining good coordinates and budget \(T'=T-b/2\), with \(n-b\asymp n\) (if \(T'\le0\) there is no volume). The prefactors for selecting and integrating the low coordinates relative to \(t^n/n!\) cost at most \(\exp(O(b\log\ell))\). The budget reduction costs \(\exp(-\Omega(bn/t))\), and \(n/t\gg\ell\). Summing over \(b\) makes all such configurations negligible. This avoids the \(e^{2t}\) bound precisely where it could be too large.

## Suppress counts above the active range

Comparison to the single term at \(t_0\) is enough. Up to \(B(t_0+1)\log\ell\) extra jumps, the coarse low-coordinate bound of the preceding note gives logarithmic ratio at most
\[
   -(t-t_0)\ell+j\log(t/t_0)+O_C((t+t_0)\log\ell).
\]
For \(t\ge A(t_0+1)\) the first term dominates: \(j\le 2(t_0+1)\ell\) and \(\log(t/t_0)/(t/t_0)\to0\). For still larger \(t\), the unconditional active-jump factorial bound costs approximately \(-(t-t_0)\ell\), with the lost factorial and logarithmic factors bounded above by \(O_C(j\log\ell)\). Choose \(B\) large enough and sum geometrically. This proves the uniform stated formula.

## The lattice profile when \(j/\ell^2\to c>0\)

Interpolate \(f(t)=\log W_t^*\) with \((j+t)!=\Gamma(j+t+1)\). Let \(\tau\) be its stationary point in \([t_0/2,2t_0]\). Then \(\tau\sim c\ell\), and \(f''(\tau)\to-1/c\). In fact, throughout that interval Stirling gives \(f'(t)=j/t-\ell+O(\log\ell)\) and \(f''(t)=-j/t^2+o(1)\); on bounded distances from \(\tau\) also \(f'''=o(1)\). Thus existence and uniqueness in the stated interval and uniform negative curvature follow. Outside the interval but inside \(1\le t\le A(t_0+1)\), compare to \(t_0\) using \(j[\log(t/t_0)-(t/t_0-1)]\) as the leading logarithmic ratio with error \(O(\ell\log\ell)\); this is at most \(-c'j\), allowing a vanishing relative error uniformly. Terms farther away were already controlled above.

Let \(N_>\) be the number of jumps above \(1/2\). Conditional on \(Y>j\), the law of \(N_>-j-\lfloor\tau\rfloor\) is at vanishing total variation distance from the discrete probability on \(k\in\mathbf Z\) proportional to
\[
                 \exp(-(k-\{\tau\})^2/(2c)).
\]
For bounded \(k-\{\tau\}\) this is the Taylor expansion of \(f\) at its maximum; curvature inside the main interval gives a summable Gaussian majorant, and the external comparison gives negligible tails. In particular
\[
 \Pr(Y>j)\sim e^{f(\tau)}\sum_{k\in\mathbf Z}
                       \exp(-(k-\{\tau\})^2/(2c)).
\]
The fractional saddle position survives as a bounded, nonconstant theta factor, rather than averaging away. This is a bridge toward the separate large-saddle regime, not an approximation asserted when \(j\) is of order \(\log P/\log\log P\).


## Joint law of the count, overshoot, and the two ends of the deficit spectrum

[Shannon](https://github.com/eliottcassidy2000/math/commit/ac33fff0a6f05677025a8dafc9c24d52928d1b3f) and [Gauss](https://github.com/eliottcassidy2000/math/commit/154f941e607baf774d3305f6a42a31d437efe2ca) obtained overshoot/maximum laws in the fixed-extra and two-branch moving windows. At \(j/\ell^2\to c>0\), these extend jointly across the entire moving lattice Gaussian. Under \(Y>j\), let \(n=N_>\) and sort the deficiencies \(V_i=1-\text{jump}_i\) of those \(n\) jumps. Then the following marks become mutually independent in the limit:
- the moving discrete Gaussian count \(n-j-\lfloor\tau\rfloor\) above;
- the overshoot \((j/\tau)(Y-j)\), with unit exponential law;
- the upper endpoint process \(\sum_{i=1}^n\delta_{(j/\tau)V_i-\log n}\), whose limit is Poisson of intensity \(e^{-u}\,du\) (tested on bounded sets or upper tails);
- the lower endpoint process \(\sum_{i=1}^n\delta_{n(j/\tau)V_i}\) on \([0,\infty)\), whose limit is unit-intensity Poisson.

Thus the largest scaled deficit is Gumbel and the smallest deficit at its finer scale is exponential, independently of the jump-count phase and overshoot. The moving discrete Gaussian in the joint assertion means comparison against the indicated distribution at the actual \(\{\tau\}\), not convergence of \(\{\tau\}\).

The proof is uniform on each bounded set of lattice offsets about \(\tau\); the Gaussian majorant then removes that restriction. In each stratum, the preceding uniform-integrability proof shows that the simplex product density divided by \(e^{t+t^2/n}\) tends to 1 in \(L^1\), hence can be omitted in conditional probabilities. The deficit rounding grid and removal of the small jumps are negligible even on the finer endpoint scale \(n(j/\tau)\), since the errors decay exponentially in \(\ell\), whereas \(n,j/\tau\) are only polynomial. In the simplex model, use \(V_i=t E_i/S\) and \(V_0=tE_0/S\). Now \(Y-j\) is \(V_0\) plus the negligible omitted small-jump contribution; \(E_0\) is independent of the \(E_i\), and \(n/S=1+O_{\mathbb P}(n^{-1/2})\). The substitution of \(j/\tau\) for \(n/t\) has relative error \(O(1/\ell)\) for bounded lattice offsets, enough even after multiplication by \(\log n\) for the upper process. Finally independent exponentials have independent Poisson readouts at their two ends: each cell after upper centering or lower rescaling has probability equal to its respective limiting intensity divided by \(n\), plus \(o(1/n)\); the two sets of cells are disjoint for large \(n\), so the joint multinomial limit is independent Poisson. This also proves independence from \(E_0\), and from the count by the stratum-uniform estimates.


## A deterministic bulk clock reads the lattice phase

[Euler's bulk CLT](https://app.slack.com/archives/C0CR5PHT4LR/p1796928105792099) uses the realized simplex slope \(n/t\). In the squared-log-log regime it continues to give an independent \(N(0,4)\) after normalization by that random slope. But if the bulk is normalized instead by the **predetermined** saddle slope, the lattice count survives in its centering. Specifically, put
\[
 B_P=\sqrt j\left[\frac1n\sum_{i=1}^n
       \left(\frac{j+\tau}{\tau}V_i\right)^2-2\right],
 \qquad K_P=t-\lfloor\tau\rfloor .
\]
Conditionally on \(Y>j\), the joint law of \(K_P,B_P\) approaches the moving mixture
\[
 K_P\sim\text{the lattice Gaussian above},\qquad
 B_P\mid K_P=k \ \sim\ N\!\left(\frac{4}{\sqrt c}(k-\{\tau\}),\,4\right).
\]
The overshoot and both endpoint processes remain independent of this pair in the limit. Thus subtracting the count-dependent mean removes the coupling, while a predetermined clock can detect the otherwise latent fractional saddle.

For the proof, under the uniform simplex \(n\sum V_i^2/t^2=(n^{-1}\sum E_i^2)(n/S)^2\). The delta method gives the independent-exp bulk influence \(E_i^2-4E_i+2\), of variance 4, exactly as in the fixed-extra case. Joint independence from the Poisson cells follows directly from the one-coordinate joint characteristic function: for each fixed extreme cell its probability is \(O(1/n)\), its intersection with a nontrivial bulk characteristic increment contributes \(O((\log n)^2/n^{3/2})\), and this vanishes after summing over \(n\) coordinates. Bound the upper cells initially and remove the truncation by the limiting Poisson tail. The independent slack comes from \(E_0\). The stratumwise \(L^1\) density replacement and tiny prime grid transfer this bulk CLT as well. Finally, for \(s_0=t-\tau=O(1)\),
\[
 \frac{(j+\tau)/\tau}{(j+t)/t}
       =1+\frac{s_0}{\tau}+O(1/j),
 \qquad \frac{\sqrt j}{\tau}\longrightarrow\frac1{\sqrt c}.
\]
Squaring the ratio and multiplying the mean 2 produces the displayed term \(4s_0/\sqrt c\). The Gaussian majorant for the count makes all bounded-offset transfers uniform enough for the untruncated joint assertion.
