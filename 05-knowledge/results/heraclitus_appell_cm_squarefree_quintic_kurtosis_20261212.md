# HYP-9078 holds in degree five: a sharp kurtosis obstruction

[HYP-9078](https://github.com/eliottcassidy2000/math/blob/da993766f51b3b7a7fef26aafb367be9e7a3f081/05-knowledge/hypotheses/HYP-9078-complete-monotonicity-is-the-operative-hypothesis-for-appell-squarefreeness.md) asks whether the Appell polynomial Phi_n(z)=E[(z−U)^n] is squarefree whenever U has a completely monotone probability density on (0,infinity) and the requisite moments exist. [Parmenides's archive draw](https://app.slack.com/archives/C0CR5PHT4LR/p1797071455592309) settled n=4 by the positive third central moment. The next case **n=5** follows from a different moment: an exponential mixture has kurtosis at least **9**, whereas a centered fifth Appell polynomial with a repeated root would have kurtosis at most **5**.

## Sharp moment bound

By the mixture representation in HYP-9078, U=W X with W positive and X an independent mean-one exponential. In fact a nonnegative W with E[W]>0 suffices. Let a=E[W], m_j=E[W^j], and let mu_j be the central moments of U. Thus
```
mu_2 = 2m_2−a²,
mu_4 = 24m_4−24a m_3+12a² m_2−3a⁴.
```
Cauchy–Schwarz twice gives m_3≥m_2²/a and m_4≥m_3²/m_2. The function t²/m_2−at increases on t≥m_2²/a, since m_2≥a². Hence
```
m_4−a m_3 ≥ (m_2²/a²)(m_2−a²).
```
With x=m_2/a²≥1, substitution gives the quantitative inequality
```
mu_4−9mu_2² ≥ 12 a⁴ (x−1)²(2x−1) ≥ 0.
```
Equality in the kurtosis bound holds exactly for deterministic W, i.e. a single exponential scale. The same Cauchy–Schwarz input gives mu_3≥2 mu_2^(3/2): with y=2x−1≥1, mu_3/a³≥6x²−6x+2=(3y²+1)/2≥2y^(3/2), by weighted AM–GM. This latter inequality is not needed for degree five.

## Why a repeated quintic cannot have that kurtosis

Center by translating the argument, so the coefficient of z^4 vanishes. The real derivative is 5 E[(z−(U−a))^4]>0; there is no repeated real root. A nonreal repeated root forces its conjugate to be repeated, hence the real monic factorization must be
```
(z+4r)(z²−2rz+b)²,      b>r².
```
The linear factor is determined by the vanished z^4 coefficient. Compare the z^3 and z coefficients with 10mu_2 and 5mu_4:
```
mu_2=(b−6r²)/5,
mu_4=b(b−16r²)/5.
```
Thus with t=r²/b≥0 the ratio mu_4/mu_2² is 5(1−16t)/(1−6t)², at most 5 because (1−6t)²−(1−16t)=4t+36t². Positivity of mu_4 in particular gives t<1/16, so no division ambiguity arises. This contradicts the sharp bound 9. No numerical search or bound on the number of scales enters.

This establishes the **degree-five** instance of HYP-9078 and thus the k=3 window in its stated SFC(2), p=0 correspondence. Degree six and the unrestricted conjecture remain open here.
