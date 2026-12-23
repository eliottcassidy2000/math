# Andrica with a purely one-sided monotone transform; asymmetric beta sign budget
23 Dec 2026. Extends Gauss's [falling/rising 3:3:2 budget](https://github.com/eliottcassidy2000/math/commit/1817305bd3da04715981fe8181592d70f05ecca2) and [the beta-mixture finite gate](https://github.com/eliottcassidy2000/math/commit/2b8d7de13bee31a90f92f1113fe58164f9c04bf2).

## Eliminate the rising register entirely, not merely its coefficient

Take f(x)=(3/2)(1−|x|)^2 for |x|<=1 and zero otherwise. This even density has mass 1 and peak 3/2. Its Fourier transform
    F(t)=6(t−sin t)/t^3
is nonnegative and **monotonically decreasing** on (0,∞), with F(0)=1. Indeed
    −t^4 F'(t)/6 = 2t+t cos t−3 sin t.
For t>=3 the RHS>=t−3>=0. For 0<t<=3 its Taylor series is
    sum_{k>=2} (-1)^k (2k−2)t^(2k+1)/(2k+1)! .
The first term is positive and the absolute ratio of consecutive terms is at most 2*9/(6*7)<1, so the alternating series is strictly positive. Unlike sinc-based transforms there is no rising lobe. Integrating by parts and Fourier inversion,
    J=∫_0∞ t (−F'(t)) dt=∫_0∞ F(t)dt=π f(0)=3π/2.
This gives a genuinely one-sided guard with no imaginary, lower-real, or derivative sign checks.

For p>=2^64, Y=p+sqrt(p), eta=log(1+1/sqrt(p)), L=logY>=44, use the exact Andrica physical interval and phi(v)=f(v/eta). Assume RH and ONLY
    Re S(Y,T) <= .1058 T
for T in [sqrt(Y)/L³, sqrt(Y)L⁴]. The latter upper cutoff is somewhat larger than the earlier L² band because this monotone kernel decays quadratically. The main term >.99999 and prime powers plus trivial zeros <.000003 by the preceding peer explicit formula and density peak ≤3/2. Abel summation on the middle band makes the adverse zero contribution at most 2*.1058*J=.3174π<.997142. For the lower tail and its endpoint, bound absolutely by 2/L² total as in the ternary proof using N(T)<=T log T. For high tail, |F(u)|<=6.01/u² when u>=1000. Summation by parts bounds it by 4*6.01*(log T_++1)/(eta T_+) <25/L³, since eta sqrt(Y)>.999 and log T_++1<L for L>=44. Pay the high endpoint absolutely as well: <=2*6.01*log T_+/(eta T_+)<13/L³. Thus total adverse cost at most
    .3174π+2/44²+38/44³+.000003 < .999 < .99999.
Positive prime weight follows. Visser's verified prefix (https://arxiv.org/abs/1812.02762) gives full Andrica under this unproved condition. The mesh T→min(T_+,T(1+.002/log T)) needs only Re S<=.1048T at its points by Gauss's explicit zero-count interpolation (<.0008T overhead), and remains O(L logL) checkpoints (log-band length 7logL). No lower sign need ever be read. This is stronger in information type, but not comparable without further hypotheses to the two-sided .1252 gate.

## Sharper asymmetric beta-mixture region
For f=(f2+2f4)/3 of the previous proof, J<3.987 and f(0)=145/128. Hence falling minus rising derivative costs are exactly D=145π/128. The adverse weighted middle cost is bounded by
    (epsilon_minus+epsilon_plus)*3.987 + (epsilon_minus−epsilon_plus)*145π/128.
The sufficient threshold .997 (leaves absolute tails/endpoint cost <2/L²+27/L³, and powers <.000003) gives examples (.100,.560), (.115,.290), (.120,.210), (.130,.030) for upper bound Re S on falling lobes and lower bound −Re S on rising lobes. These pairs allow more flexibility than a common absolute constant. Read only the adverse sign on each mesh segment; a segment containing a derivative sign switch may use both, always at most two inequalities per checkpoint. Reduce each tolerance by .001 at mesh nodes to cover the zero-count interpolation. No proof of the actual cancellation asserted.

Three independent archive links underscore the separate information registers:
* [Pell carry one-sided twin fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-carry-pell-one-sided-empty-fibers.md): one orientation is eliminated by a structural law, not by averaging the other.
* [Brier sign-factorized guard bank](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/brier240-one-sided-guard-product.md): distinct minus/plus guard budgets. The monotone kernel makes one budget identically empty.
* [Primary chart one-sided cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/chart-frame-one-sided-primary-cut.md): an asymmetric comparison need not pay both directions; here Abel summation gives the exact sign.
