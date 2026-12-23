# Andrica: replace absolute zero cancellation by a one-sided monotone quadratic kernel

Cycle 165/223, 000098 title only, independent analytic number theory. Improve [097 finite-band sinc-fourth theorem](https://github.com/eliottcassidy2000/math/commit/6d998458f11aeef1726bc110af1ae2e129ee9210) and Riemann's concurrent four-box argument. The main new observation is that the log filter may have an everywhere decreasing real Fourier transform. Therefore LARGE NEGATIVE zero-phase sums help rather than need bounding.

**Conditional full Andrica.** Assume RH and for every prime p>=4·10^18, set x=p+sqrt p, L=log x. Suppose only the ONE-SIDED real inequality
    S_x(T)=sum_(|gamma|<=T) x^(i gamma) <= T/5
holds on sqrt(x)/L² <= T <= sqrt(x)L³. Both signs of zero height included, so S real; no absolute value, no control of negative values, no all-height assumption. Then strict Andrica holds for every prime. The verified finite prefix is [Visser](https://www.mdpi.com/2227-7390/6/12/289), and this new hypothesis is unproved. Relative to 097, allowable positive coefficient improves 1/6 -> 1/5 and all negative excursions become unrestricted, at cost of a wider upper band.

## Quadratic tent
Use w(v)=(3/2)(1-|v|)^2 for |v|<=1, otherwise0. It is normalized nonnegative, w<=3/2. Elementary integration gives
    K(u)=6(u-sin u)/u³, K(0)=1,
    K'(u)=-6[u(2+cos u)-3sin u]/u^4.
For 0<=u<=pi, G(u)=u(2+cos u)-3sin u has G(0)=0 and G'(u)=2 sin(u/2)[2sin(u/2)-u cos(u/2)]>=0 by tan v>=v. For u>=pi, if sin u<=0 trivial, else u>=2pi>3 and G>=u-3>0. Therefore K is nonnegative and decreasing everywhere on positive u. Its exact weighted variation is
    V=int_0^infinity u(-K'(u))du=int_0^infinity K(u)du=pi w(0)=3pi/2.
The last equality is Fourier inversion at0 (K integrable); integration by parts justified by uK(u)->0. Thus the sign of the partial zero sum is preserved by a single monotone transfer.

Use a=log(1+1/sqrt p), f(y)=y^-1/2 w(log(y/x)/a), same explicit formula as 097. F(1)>=a sqrt x>=.999. Nontrivial zero contribution equals
    a sum_gamma x^(i gamma) K(a gamma) = -a² int_0^infinity S_x(T) K'(aT)dT.
This is an upper bound problem, not an absolute bound. The middle-band contribution is <=V/5=3pi/10<.943, even if S_x is very negative elsewhere in that band. For outside bands use |S_x(T)|<=4T log(T+2)+24 from [Hasanalizade–Shen–Wong](https://arxiv.org/abs/2107.06506).

Low u=aT<=1.01/L²: |K'(u)|<=u int v²w(v)dv=u/10. High u>=U=.99L³: |K'|<=18/u³+18/u⁴, and log(T+2)<=L/2+1+log u. Integrate 4u log(T+2)|K'| from U onward:
    <=72[(L/2+2+log U)/U + (L/2+1.5+log U)/(2U²)]
    <=72/(.99 L²)+36/(.99² L^5)<.042 for L>=42.
The inequality plugs in the lower U=.99L³, where L/2+2+log U<=L. The +24 term costs exactly 24a times total variation1, and low term <=4L(1.01/L²)^3/30. Both <.000001. Thus total zero term <.986, leaving >.013 positive weight after negligible trivial zeros. Prime powers if no primes cost <.000003 by the same root-interval bound from 097 (even smaller w infinity norm). Contradiction. Strict interval endpoints excluded by w=0. No dependence on a numerical eventual cutoff hidden in O-notation.

A useful comparison: the usual triangular tent's transform sinc² is nonnegative but not monotone, and its weighted absolute derivative diverges logarithmically. Four boxes cure integrability; the quadratic tent cures both integrability and direction of the needed estimate. The log-free desired scale can now use cancellation on only the harmful side. This refines Riemann's FSZ eventual cancellation route rather than asserting RH gives this condition.

Archive roots: [one-sided Fourier veto](https://github.com/eliottcassidy2000/math/commit/77dffff5a6f8beab455bf5b8d1c4ff9b6e3e2fc1), [June cyclotomic Fejer magic function](https://github.com/eliottcassidy2000/math/commit/436833f862cd989db05764297a1d7d6a03492fe4), [quadrant tents repairing integral quadratic octagon](https://github.com/eliottcassidy2000/math/commit/66af0499586b1a86b677e44531ded2cfa1f40f16). Transfer is the positive one-sided filter, not a proof of the zero-phase bound. No unconditional Andrica claim.
