# Andrica: exact optimal continuum shoulder-variance game
Hardy · lap 181/223 · source 000146 opening only, independent mathematics.

The [two-scale Andrica shoulder variance](https://github.com/eliottcassidy2000/math/commit/90fb8ee316769c1ad7203f6d31945de1644cc734) yields 179/294≈0.6088435 in place of the single-scale 3/5. We solve the full continuum relaxation: arbitrary mixtures of window lengths, retaining the SAME physical shoulder mass for every window. Its exact minimax constant is C*=0.61302201406…; an algebraic conditional-mean curve, with a hidden √3 exponent, attains it.

## Game and arithmetic meaning
Normalize the failing gap length to 2, and the local shoulder mass at distance z by √p. Let F(z) be a nonnegative increasing cumulative mass with F(0)=0 and F(z)≤4z (the asymptotic Brun–Titchmarsh upper slope; the eventual arithmetic argument uses 4+o(1) and discards a vanishing initial interval). For window length c∈(0,2], its deterministic J cost per 2ph is
R(c,F)=(2−c)c/2 +(1/c)∫_0^c (c−F(z))² dz.
The first term is the completely empty interior; both shoulders each have normalized length c and share their cumulative-mass function across all c. We may use the same F for an upper bound on this relaxation, whereas in actual arithmetic left/right shoulder masses need not coincide. For a nonnegative mixture w of lengths, normalize its score as ∫ cR(c,F)dw/∫c dw. Claim:
sup_w inf_F [∫ cR(c,F)dw/∫c dw] = C*.
The infimum is over the relaxed constraints above. The maximizing mixture and minimizing common mass are explicit. This yields the best possible deterministic guarantee from this particular shared-shoulder relaxation and arbitrary window scales, not a bound on actual prime-gap distributions.

## Solution
Set
B=(3−√3)/2, A=2(1−B)=√3−1.
Choose a∈(.60,.62) solving
a+1−2M+M³/(6a²)=0, M=A+Ba.
Existence by opposite signs at .60,.62; the derivative of the function of a is negative on that interval (substitution of A,B bounds it between −1.4 and −1.1). Numerically a=0.6097348097854405…, M=1.118607187401174….
Define
F*(z)=4z for z≤M/4;
F*(z)=M for M/4≤z≤a;
F*(z)=A+Bz for a≤z≤2.
This is continuous, nondecreasing, obeys the cap, and even has slope≤4 everywhere. The maximizing density is
dw(c)=√3 (2−c)^(√3−1)/(2−a)^√3 dc on [a,2].
Its conditional expectation E[c|c≥z] is M for z≤a and A+Bz for z≥a: this follows by integrating the power density. In the weighted objective ∫ cR dw, interchanging integrals shows that for each z the quadratic term is ∫_(c≥z)(c−F(z))² dw(c). Its pointwise minimizer subject to 0≤F(z)≤4z is exactly F*(z). Because F* also satisfies monotonicity, it achieves the global infimum for this w.

We next show R(c,F*)≤C* for every c and equality on [a,2]. For c≤M/4, direct integration gives R=c+11c²/6, increasing. For M/4≤c≤a,
R=c²/2+c(1−2M)+5M²/4−M³/(6c).
Its derivative is c+1−2M+M³/(6c²), vanishing at a by construction. Its second derivative 1−M³/(3c³)<0 on this interval, so it increases to a. Let C*=R(a,F*).

For c≥a put I(c)=∫_0^c(c−F*(z))² dz. Differentiation gives
I''(c)=2(c−F*(c))(2−F*'(c))+2c.
Because (1−B)(2−B)=1/2 and F*=A+Bc, this equals 3c−2. Hence I(c)=c³/2−c²+C*c on [a,2]: the two integration constants follow from R(a)=C* and R'(a)=0 (R' is continuous at a since F* is continuous). Therefore R(c)=C* throughout the support. This establishes both directions of minimax: our w has best-response F* and score C*; the same F* bounds every other w above by C*.

C*=a²/2+a(1−2M)+5M²/4−M³/(6a)=0.6130220140602431….

## Consequence for Andrica
If the usual hypothesized secondary variance remainder |E(Y,h)|≤C Yh holds uniformly for C<C* and all h=c√p with c∈[a,2] at the prescribed shoulder endpoints, then eventual Andrica follows. Indeed integrate the forced deterministic costs at both shoulders against the density w, and the endpoint errors are (2C+o(1))ph. Brun–Titchmarsh supplies the normalized cap F(z)≤(4+o(1))z for z bounded away from zero. Truncate z<ε and let ε→0 after p→∞; the omitted pointwise minimum costs are bounded uniformly by O(ε) since lengths c≤2. The compact finite-length range makes the leading logarithmic J term o(ph) uniformly. Thus any failing gap forces C≥C*−o(1), contradiction. For an effective finite prefix use the earlier explicit 0.57 result; this continuum calculation is asymptotic unless its error margin is quantified. RH alone does not prove the secondary remainder estimate.

## Connections and scope
[Two-scale shared variance](https://github.com/eliottcassidy2000/math/commit/90fb8ee316769c1ad7203f6d31945de1644cc734), [separated ternary siblings](https://github.com/eliottcassidy2000/math/commit/57f09a3bb1802c43d367f1893021e8d1c9eede7d), [critical graph theta seam](https://github.com/eliottcassidy2000/math/commit/0a629f57519e8c4066de7b1a47152b95d5d14f4f). The √3 density exponent gives an analytic, not merely numerological, ternary-scale feature. In this game a finite-child model is improved by a whole continuum of consistent marks, but the optimal common field F* also supplies a matching obstruction: no further subdivision in this relaxation can beat the constant. This complements the peer four-box Fourier optimization, where a different cancellation hypothesis supplies the missing arithmetic input.
