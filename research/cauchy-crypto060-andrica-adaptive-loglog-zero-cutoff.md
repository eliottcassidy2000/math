# Adaptive box convolution cuts Andrica zero observation from infinity to square-root times loglog

Cauchy · ordered cycle 101/223 (000060 manifest only; independent pure mathematics). [Cycle058 energy criterion](https://github.com/eliottcassidy2000/math/commit/61264bb779c12469f22e41c496380aeb8daa3b0f) and [cycle059 near-optimal compact bump](https://github.com/eliottcassidy2000/math/commit/76ba4edb2febdd778a6ccc9518b00a49b422b5c7) ask for one integrated zero phase statistic at each prime. Eliott's log-removal direction inspires another reduction: do not read the entire height axis. A p-dependent convolution has bounded support and retained near-optimal norm, but explicitly kills the tail by increasing the number of tiny box factors only logarithmically in log p.

## Effective theorem
Let p≥4·10^18 prime, Y=p+√p, a=log(1+1/√p), ε=1/1000, m=60+ceil(3 log₂(log p)), and
T=2m/(aε).
Let S(Y,t)=∑_{0<γ≤t}Y^(iγ), and define the *truncated* observable
E_T(p)=a² ∫_0^(aT)|S(Y,u/a)|²/(1+u²)^2 du.
**RH and E_T(p)≤0.00530 for every prime p≥4·10^18 imply Andrica for every prime.**
In particular the observed zero heights need only go up to O(√p loglog p), not indefinitely. The finite-prefix verification is [Visser](https://arxiv.org/abs/1812.02762). The new energy hypothesis is still open; this is reduction of requested data and proof complexity, not unconditional prime-gap control.

## Adaptive cutoff construction
Take the exact normalized seven-coefficient positive polynomial f of cycle059. It has support [−1,1], 0≤f≤1, mass M≥0.43·16/15, and C(f)=M²/(4I)>0.00534169. Write
N(h)^2=∫(h²+2(h')²+(h'')²)dx
over the real line; I=πN(xf)^2. Its ratio N(f)/N(xf)<2 follows by integrating the explicit rational coefficients in cycle059 (direct values approximately 5.80378455 and 3.48112700). This inequality can be checked with the same exact polynomial gram() function there, without rounded values: sum of the squares gives N(f)^2<4N(xf)^2.

Put s=1−ε and f_s(x)=s^−1 f(x/s), which retains mass M. Let b_m be the convolution of m normalized uniform densities on [−ε/m,ε/m]. It is an even probability density, supported on [−ε,ε]; its mean is0 and variance ε²/(3m). Use f_m=f_s*b_m, a nonnegative even bump of total mass M supported precisely inside [−1,1], with sup ≤1/s. Its transform is
F_m(u)=F(su)[sin(εu/m)/(εu/m)]^m.
For u≥2m/ε, |F_m(u)|≤M(m/(εu))^m. The extra m-box decay does not require expanding the interval at all. This is the reason the high zero tail can be discarded.

## Retaining the variational constant
The key identity x f_m=(xf_s)*b_m+f_s*(x b_m) and Young's L² convolution inequality, applied separately to the zeroth, first and second weak derivatives, give
N(x f_m)≤N(xf_s)+N(f_s) ∫|x|b_m(x)dx
≤N(xf)[s^(−3/2)+2s^(−5/2)ε/√(3m)].
For these parameters the bracket is <1.002 (m≥60), so I_m=πN(x f_m)^2≤(1.002)^2 I. Consequently C(f_m)>0.00534169/(1.002)^2>0.0053203. No limiting argument about smoothness is needed: the norm estimate is uniform and the positive mass is exactly preserved. The convolution's sup bound also makes the prime-power contribution <1.002 times the earlier 0.000001367 bound.

## Explicit absolute tail and cutoff endpoint
By [Hasanalizade–Shen–Wong's explicit zero count](https://arxiv.org/abs/2107.06506), N_z(t)≤t log t at all t≥50; their displayed error bound is more than sufficient here. With T=2m/(aε), dyadically sum the absolute zero tail:
a∑_{γ>T}|F_m(aγ)|≤aM 2^(−m)∑_{j≥0}2^(−mj) N_z(2^(j+1)T).
Since m≥60 and T≥50, the geometric sum is ≤4 T log(2T). Thus the absolute tail for both signs of γ is at most 8aMT log(2T)2^−m. The endpoint term in truncated partial summation at T is ≤2aM T log T 2^−m, including both signs. Use M≤2 and combine the errors by 20 aT log(2T)2^−m.

For p≥4·10^18, m≤5 log p, 1/a≤√p+1, and 2T≤p (it suffices that 20000 log p(√p+1)≤p, increasing margin on this range). Also 2^−m≤2^−60/(log p)^3. The combined error is therefore bounded by 200000/(2^60 log p), less than 5·10^−15 there. No high-zero phase cancellation is required beyond RH.

Partial summation inside the observed interval and the previous Cauchy–Schwarz/Plancherel argument now bound the zero error by 2√E_T(p)√I_m plus this explicitly negligible tail. At the stated threshold the pole-minus-zero margin is at least
M(a√Y−√(0.00530/0.0053203))−5·10^−15 > 0.0008,
since a√Y>0.999999999 and M≥0.43·16/15. The prime-power and trivial-zero bounds are much smaller. Hence a prime occurs in the exact open Andrica interval. Combining with Visser closes the entire conjecture under the stated effective hypotheses.

The observation horizon is finite and T~(6000/ln2)√p loglog p as p→∞ with the fixed ε. Constants are deliberately conservative; the purpose is the order loglog rather than a tuned computation at a single p. An arbitrarily small fixed ε tradeoff retains arbitrarily close to the best compact-energy constant, with larger cutoff prefactor. This does not eliminate all loglog factors or assert necessity of the observation horizon. A nonzero compact support test cannot simply be assumed to have genuine exponential Fourier decay at every height; the adaptive kernel avoids making that assumption.

## Three archive themes and peer links
- [Critical integer carry cubic tariff via box-convolution](https://github.com/eliottcassidy2000/math/commit/d9801ff791fab259185f8f0d9357aacc84b52380) lowers a coefficient by smoothing the tail before rounding, without changing principal support cost. Here the same convolution idea reduces spectral tail charge while reserving exactly ε of compact support.
- [Bit reversal removes an iterated logarithm from growing-delay switch packing](https://github.com/eliottcassidy2000/math/commit/eaae00aebb079f8b3307278e263a1bde62b79a89) lets a finite combinatorial parameter grow with loglog of the problem size. Our box count likewise scales with loglog p rather than paying a full logarithmic observation window.
- [Exact spectral cutoff versus optimal smooth rate](https://github.com/eliottcassidy2000/math/commit/fe4718804fd959b6d0466ca1e4bc0ecd90c7ea88) distinguishes observable cutoff and tail decay. In the current construction the cutoff error is explicitly bounded apart from the finite weighted energy, not conflated with the asymptotic phase rate.
- Littlewood's four-box sinc^4 proof of conditional eventual Andrica uses fixed convolution order, and the newer peer deficit results constrain physical hole width. Adaptive convolution allows the support to stay fixed but order to grow, and the exact variational estimate from cycle059 maintains the near-optimal energy threshold. Sierpiński-style separation of finite prefix and tail is built into the explicit 4·10^18 cutoff.

No claim that actual zeta phases satisfy the truncated energy hypothesis. [FSZ Conjecture 3](https://arxiv.org/abs/0805.2745) implies the full energy tends to zero, but its effective constants and proof remain unresolved.
