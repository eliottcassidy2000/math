# Uniform bounds for two lists of binary readings

**PROVED with the cap inputs.** Use the [unweighted lists](../cassidy_peaks_20261230/UNWEIGHTED.md) on disjoint sets of split primes with
$$
 j^7/16\le h\le2j^{11},\qquad X=j^{11}/h,\qquad
                   t=\sqrt{jh},\qquad F=t\sqrt X=j^6.
$$
In the original reading $D_i(h)$, the sign at a retained label $m\in(X,2X]$ is $\operatorname{sgn}\cos(2\pi\sqrt{jhm})$. A modified reading $\widetilde D_i(h)$ uses one permanent offset per label, described below. For either sampling rule of the unweighted lists, almost surely the following bounds hold uniformly in $h$ and all available colors as $j\to\infty$:
$$
 \begin{aligned}
 |D_i(h)| &\le X^{1/4}F^{378/3695+o(1)},\\
 |\widetilde D_i(h)|&\le X^{1/4}F^{189/1861+o(1)} .
 \end{aligned}                                                     \tag{1}
$$
The smaller exponent is exactly the new [smooth cap maximum bound](CAP.md). Both readings have the one-sided Hardy criterion. In particular the modified criterion is
$$
    \widetilde D_1(h)\widetilde D_2(h)
                       \ll_\epsilon j^\epsilon\sqrt X                 \tag{2}
$$
on all rows at the Cassidy returns for each $\epsilon>0$. The assertion of (2) itself remains **OPEN**. Bounds (1) give cancellation over the list size bound $20\sqrt X$ for $X>F^{4\gamma'+\eta}$ with any fixed $\eta>0$, using the appropriate exponent $\gamma'$ in (1). This is a comparison with the size bound, without a lower bound for every particular list size.

## A fixed shift encoding the fundamental harmonic

After forming the lists, assign each retained label $m$ an independent random phase $\sigma_m$ on the unit circle with probability density
$$
                          \pi\max(0,\cos(2\pi s)).
$$
Use the same phase wherever this label occurs. Replace the sign at $m$ by
$$
             b_m(x)=\operatorname{sgn}\cos(2\pi(x-\sigma_m)),
                           \qquad x=\sqrt{jhm}.
$$
Its expectation is exactly $\cos(2\pi x)$. In fact the density is $\pi(\cos(2\pi s)+|\cos(2\pi s)|)/2$. The absolute part integrates to zero against the sign by a half-turn, and the first part gives $\cos(2\pi x)$ by elementary integration. Ties have probability zero. Conditional on the lists, the discrepancy between $\widetilde D_i(h)$ and the cosine sum on its labels is therefore $O(X^{1/4}\sqrt{\log j})$ simultaneously, almost surely for all large tables. For instance, for a sign with arbitrary mean, the log moment generating function after centering has second derivative the variance of a sign under a tilted probability measure, hence at most one. Integrating twice and applying the exponential bound gives probability at most $2e^{-a^2/(2n)}$ at deviation $a$ in $n$ independent terms. Use $n\le20\sqrt X$ and $a=100X^{1/4}\sqrt{\log j}$. Summing over colors, rows and $j$ costs a convergent series. This uses independence between labels within a row alone.

One can implement the reading by integer square roots. With the [private-prime rule](../cassidy_peaks_20261230/UNWEIGHTED.md#one-allocation-with-private-primes-even-across-scale-ranges), take $Q=2^{100L}$ for the range $2^{L/2}<j\le2^L$. Round the phase down to $s_m/Q$, and give each of the $Q$ cells a rational probability within $O(Q^{-2})$ of its integrated density, summing exactly to one. Such probabilities follow by nonnegative rational approximation with error $Q^{-2}$ and renormalization. The expected sign changes by $O(1/Q)$ uniformly, since only cells containing the two jumps matter for rounding, the density is bounded and the probability errors sum to $O(1/Q)$. Thus the preceding error estimate is unchanged. Define the shifted sign by testing whether
$$
       \left\lfloor\frac{\lfloor\sqrt{16Q^2jhm}\rfloor-4s_m}{Q}\right\rfloor
                              \bmod4\in\{0,3\}.
$$
This uses the right-hand value at a jump. For the original per-table selection a single phase per label can instead be kept at successively increasing binary precision, or phases can be fixed independently per table. The simultaneous estimates work in both cases.

## Comparing the actual rows

For $a=g=r_2/4$ or the rough squarefree function $f_Y$ of [the unweighted argument](../cassidy_peaks_20261230/UNWEIGHTED.md#why-the-half-power-is-exact), denote by $T_a(h)$ either
$$
       X^{-1/4}\sum_{X<m\le2X}a(m)m^{-1/2} B(\sqrt{jhm})
$$
with $B(x)=\operatorname{sgn}\cos(2\pi x)$ or with $B(x)=\cos(2\pi x)$. In both cases let $A=\max_h |T_{f_Y}(h)|$. Write $D_i^*$ for the corresponding original or modified reading. Then almost surely
$$
       \max_{i,h}|X^{-1/4}D_i^*(h)-T_{f_Y}(h)|
                      \le A/l+O(\sqrt{\log j}),\qquad
       A=j^{o(1)}\max_h |T_g(h)|                                    \tag{3}
$$
with the two-sided subpower interpretation and the parameter $l$ tending to infinity in the corresponding sampling rule. The normalized random sign deviation above is included in the error. Indeed [the unweighted proof](../cassidy_peaks_20261230/UNWEIGHTED.md#simultaneous-control-of-sampling-and-rounding) uses the exact $d^{-3/4}$ dilation for the mean and only $|B|\le1$ in the last independent rounding estimate. Both properties still hold for the cosine. For the latter estimate on the cosine, each independent centered weighted Bernoulli has absolute magnitude at most one and variance at most its inclusion probability, so the same exponential estimate applies.

For the cosine, $T_g$ is the real part of $U_X(t)$ from [the cap bound](CAP.md), since the rows have $t\ge X/64$. This proves the second line of (1). Under Hardy the sharp multiplier instead gives a subpower. Conversely the [first harmonic extraction](../cassidy_peaks_20261230/INTEGER.md#isolating-the-first-harmonic) at band $M$ uses interval width $B_0=M/2$ or $M$. For the real cosine reading the multiplier on $1\le u\le\sqrt2$ should be
$$
                    8\phi((B_0/M)u^2)u^{-1/2},
$$
because the positive-frequency coefficient is $1/2$. The width-normalized weight is $B_0^{-1/4}m^{-1/2}$. The mesh error follows from Lipschitz continuity of the cosine and is $O(B_0^{1/4}j\sqrt{B_0}/t)=O(1)$ on the same interval of tables as in that extraction. Endpoint costs are unchanged. Thus any smooth band peak at least $t^\kappa$ for fixed $\kappa>0$ implies a power-sized $A$ on every table in the stated interval, which includes Cassidy returns. By (3) all colors at its maximizing row have the same direction of imbalance and (2) fails along such a sequence. This proves the equivalence.

## Cost of retaining the original sharp sign

Let $\alpha=810/1861$, $\gamma=189/1861$ and
$$
             d=\alpha/4-\gamma=27/3722,\qquad
        \gamma'=\frac{\gamma}{1-d}=\frac{1755}{17144},\qquad
                          X_*=F^{\alpha/(1-d)}.
$$
Use the [majorant and minorant of the sign](../cassidy_peaks_20261230/INTEGER.md#necessity-of-the-integer-test) with
$$
            K=8+\left\lceil F^{d/(1-d)}\max(1,X/X_*)^{3/8}\right\rceil.
$$
The mean term costs $O(X^{1/4}/K)$ by positivity of $g$. This is $O(F^{\gamma'})$ at $X_*$ and drops on either side, as $(X/X_*)^{1/4}$ below and $(X/X_*)^{-1/8}$ above. At the $k$th harmonic use [the two bounds in (1)](CAP.md#the-longer-divisor-variable) at $kt$:
$$
  |U_X(kt)|\ll_\epsilon (2kF)^\epsilon
        \min\big\{(kF)^{1/30} X^{3/20}+X^{7/30}+(kF)^{-1/90}X^{1/4},
                          (kF/\sqrt X)^{27/208}\big\}.
$$
Coefficients $O_A(k^{-1}(1+k/K)^{-A})$ allow replacing $k$ by $K$ in each positive power after summation, with a subpower loss. Replace $k$ by 1 in the negative power. Use the first resulting bound below $X_*$ where it increases with $X$, and the second above $X_*$ where it decreases. At $X_*$ one has $KF\asymp F^{1/(1-d)}$ and $X_*\asymp(KF)^\alpha$, so both estimates there are of order $F^{\gamma'}$. In particular $X_*^{1/4} F^{-1/90}=o(F^{\gamma'})$ since $d/(1-d)<1/90$. This proves the first line of (1) by (3). An argument based only on the cap exponent at every harmonic would miss this improvement.

If the bounds in (1) are saturated up to subpowers along a sequence, the maximizing row **of the full $g$ sum** must have $X=F^{\alpha/(1-d)+o(1)}$ for the sharp sign, or $X=F^{\alpha+o(1)}$ for the cosine. The Euler comparison need not identify that row with the maximizing row of a particular list.
