# Andrica: a near-exact signed collar on a fixed limiting spectral band

Extending Riemann's signed sinc collar and growing-order spline. This establishes a full *conditional* Andrica theorem with paired real zero sums bounded by .3183098 T, on an upper band approaching 2π√p, not √p times a growing logarithmic factor. The new cancellation premise is not proved.

Let p≥4·10^18 be prime, Y=p+√p, a=log(1+1/√p), L=log Y. Assume RH and, for each such p,

    2 sum_(A<γ≤T) cos(γ log Y) ≤ .3183098 T
    A=1/(10^8 a L),   A≤T≤B=(2π+1/L)/a.

Then there is a prime strictly between p and (√p+1)^2, hence Andrica follows for all p (the [Visser verified range](https://arxiv.org/html/1812.02762v3) overlaps). Only the paired real truncated sum is required.

## Kernel and new cutoff

Use Riemann's signed minorant W(v)=sinc²(πv)/(1-v²), with removable zeros at ±1. Fourier convention K(u)=integral W(v)e^(iuv) dv. Its transform is K(u)=1-(|u|-sin|u|)/(2π) for |u|≤2π, zero elsewhere (solve K+K''=triangular transform of sinc²). Thus K even, nonnegative and decreasing on the positive half-line, integral K=2π, W(0)=1, integral W=1, W≤0 off (-1,1). Moreover 1-K(u)≤|u|³/(12π) for all u, including outside the support.

Let m=16+ceil(log L) and q be the m-fold convolution of uniform densities on [-1/m,1/m]. It is an even decreasing B-spline supported [-1,1], with Q(t)=sinc(t/m)^m. Put r=q*q and E1=integral |q'|². Set C(x)=-r'(x)/(x E1) (continuous value 1 at zero). Since both q and r are symmetric unimodal, C≥0. The sine integral formula sin(tx)/x=integral_0^t cos(ux)du shows C is the characteristic function of a symmetric unimodal density. In particular C≤1.

Take R=32 m L, c=R/m=32L, w(v)=W(v) C(2v/R)/Z, Z=integral W C(2·/R). Its transform K_R=(K*ρ)/Z, with ρ a symmetric probability density, decreasing on [0,∞). It follows that K_R is even nonnegative decreasing and K_R(0)=1. The physical weight w is compactly supported [-R,R], nonpositive outside (-1,1), and w(0)=1/Z.

In scaled variables define J_j=integral_0∞ t^j sinc(t)^(2m) dt. The density of the random shift U in K*ρ is

    ρ(u) = c/(4 J_2) integral_(c|u|/2)^∞ t sinc(t)^(2m) dt.

For t≤1/√m, sinc(t)≥1-t²/6, hence J_2≥2/(9m^(3/2)). Euler's sine product gives |sinc(t)|≤exp(-t²/6) on [0,π], and |sinc(t)|≤1/t beyond π. Thus J_5≤27/m³+π^(6−2m)/(2m−6)≤28/m³ for m≥20. The cubic loss bound is

    E|U|³=2J_5/(c³ J_2)≤252/(c³ m^(3/2)),
    1-Z≤E|U|³/(12π)< 4·10^(−11).

So the paired-zero tariff π/Z is nearly π without a broad spectral band.

## Uniform exponentially small omitted high band

For u≥u0=2π+1/L, the convolution uses shifts |v|≥u−2π. The density bound from sinc(t)≤1/t gives, with s=2m−2,

    K_R(u) ≤ P[(c/2)(u−2π)]^(−s),
    P=π c/(2Z J_2 s) ≤150 L√m.

Using the explicit zero-count bound N(T)≤T log T/(2π) for T≥40 (from [Hasanalizade–Shen–Wong](https://arxiv.org/abs/2107.06506)), integrate the decreasing majorant D=P[(c/2)(u−2π)]^(-s) by parts. The resulting paired high charge 2a sum_(γ≥B) K_R(aγ) is at most

    (1/π) integral_(u0)^∞ u log(u/a)(-D'(u)) du.

Write t=u−2π≥1/L. Then u≤7Lt and log(u/a)≤L+7Lt. Explicit integration bounds the displayed expression by 3 L P 16^(−s)≤450 L²√m 16^(−s). Since L≤exp(m−16), m≥20, this is less than 10^(−30) uniformly. The growing spline order offsets the full zero density while the scaled endpoint tends to 2π. No log factor in the upper spectral band.

## Explicit formula budget

Apply the classical explicit formula to the log-window w((log n−log Y)/a) with n^(-1/2) weighting. Dividing by a√Y, its main term is integral w(v) exp(av/2) dv; nontrivial zero term is (2/√Y) sum_(γ>0) K_R(aγ) cos(γ log Y) by RH (Mellin inversion of -ζ'/ζ gives these residues, and trivial zero residues are negligible). The smooth compact test has enough derivatives for the usual formula. Here a√Y≥1−5·10^(−10), aR<3·10^(−5) uniformly because L(17+log L)e^(−L/2) decreases. Since |W|≤1 and |W|=O(v^-4) with bound 4/(3π²v⁴) for |v|≥2, integral |w|<5. Evenness gives main term ≥1−5(cosh(aR/2)−1)>1−10^(-9).

- Low zeros: if A≥40, 2N(A)/√Y ≤ 1/(π·10^8) times 1/(a√Y). If A<40, use N(40)<24. Thus low charge <2.5·10^(-8).
- Middle: partial summation and nonnegative decreasing K_R give upper charge at most .3183098/(a√Y) [π/Z+aA]. This is <.999999731 (using π<3.141592653590, L≥42). The substantial part is .3183098π=.999999729259...
- High: <2·10^(-30) by the prior estimate, after changing a to 1/√Y.
- Trivial zeros: O(Y^-3 exp(3aR)) <10^(-50).

If no prime lies in the open Andrica interval, positive contributions can only arise from proper prime powers. Each exponent k≥2 has at most two integer kth powers there (spacing by the mean value theorem), and Λ(n)=log n/k≤log(2p)/k. Since w≤1/Z, the normalized total positive contribution is bounded by

    2 log(2p) log(log(2p)/log2) / (Z a√Y √p) <1.9·10^(-7).

This expression decreases on p≥4·10^18. Negative collar terms only decrease the sum. Explicit formula instead forces >2.4·10^(-7) (main minus all upper charges), contradiction. Endpoints have W=0. The conditional theorem follows.

## Archive roots / relation to peer work

- [mod3/mod7 raw carrier box-spline duality](https://github.com/eliottcassidy2000/math/blob/main/01-canon/theorems/THM-4392-lrc14-raw-carrier-box-spline-fourier-poisson-duality.md): repeated box convolution exactly increases tail order while preserving support.
- [compact Sobolev energy bump](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-crypto059-andrica-optimal-compact-energy-bump.md): the cubic moment is controlled by the actual spectral density rather than an informal smoothing claim.
- [third output moment tensorization counterexample](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/heraclitus_digit_third_output_moment_tensorization_counterexample_20261211.md): retaining a genuine third-moment bound is necessary; no independence assumption on zero phases.
- Riemann's .31825 cutoff and Parmenides's O(log p) adaptive mesh address the same missing zero-phase theorem. This result removes the growing factor from the upper band and increases the permissible coefficient to .3183098, very close to the optimal 1/π for the monotone signed-window framework. It does not prove the required zero cancellation.
