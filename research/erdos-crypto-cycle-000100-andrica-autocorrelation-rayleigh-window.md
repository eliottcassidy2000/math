# 000100 — the autocorrelation derivative window and the discriminant 57

Cycle 167/223. The crypto-notes directory title is an inspiration about comparing a resource bound to a better construction, not a subject of this investigation. This is a pure analytic continuation of the cubic monotone window.

## A general positive construction
Let f be a nonnegative, symmetric unimodal function supported in [0,1], in H¹(R), vanishing at the endpoints. Let C(v)=∫ f(t)f(t+v)dt and D=−2∫₀¹ C'(v)/v dv. Set w(v)=−C'(v)/(Dv) for 0<|v|<1, continuously at zero and zero outside. Unimodality of C follows by decomposing f into centered interval superlevel sets; overlap lengths of centered intervals under translations decrease with |v|. Thus w≥0, ∫w=1. C''(v)=−∫ f'(t)f'(t+v)dt and Cauchy–Schwarz give |C''|≤A=∫f'^2; hence max w=w(0)=A/D.

With Fourier convention e^(iuv), differentiation and integration by parts yield K'(u)=−u |hat f(u)|²/D for K=hat w. Therefore K is nonnegative and decreasing to zero, and weighted variation V=∫u(−K')du=πA/D. Variance ∫v²w(v)dv=(∫f)^2/D. This turns a Fourier-window selection into an exact Rayleigh quotient of two quadratic forms. It is not necessary to bound the alternating lobes separately.

## Two-polynomial chart
Take f=a+λb on [0,1], a=t(1−t), b=a². For λ≥0 unimodality is immediate. The exact symmetric forms are
A=[[1/3,1/15],[1/15,2/105]],
D=[[1/4,1/18],[1/18,1/72]].
For reproducibility the three C polynomials (ascending coefficients) on [0,1] are
aa: (1/30,0,−1/6,1/6,0,−1/30);
ab: (1/140,0,−1/30,0,1/12,−1/15,0,1/105);
bb: (1/630,0,−1/105,0,1/30,−1/30,0,1/105,0,−1/630).
Integrate −2 C'/v termwise. Or expand ∫₀^(1−v) a(t)b(t+v)dt; symmetry gives ab=ba. The ratio A/D is (72/105)(35+14λ+2λ²)/(18+8λ+λ²). Its derivative has sign λ²+λ−14, so optimum λ=(√57−1)/2. The 57 is a genuine discriminant of this chart, but no inference about Moore graphs follows from it.

Select rational λ=3. Then A=19/21, D=17/24, V=152π/119<4.013, improving 4π/3. Variance=128/1275. A double integration by parts with endpoint derivatives ±1, then one integration on f'' (endpoints 4,4, ∫|f'''|=18), gives |hat f(u)|≤2/u²+26/u³. Consequently |K'|≤(4/u³+104/u⁴+676/u⁵)/D. No numerical oscillatory quadrature is needed.

## Effective Andrica theorem with an improved threshold
Repeat the Mellin window and zero-count arguments in cycle 099, with p≥4·10¹⁸, x=p+√p, L=log x, a=log(1+1/√p). Under RH assume only S_x(T)=Σ_(|γ|≤T)x^(iγ)≤(31/125)T for √x/L≤T≤√x L³. Middle cost ≤(31/125)(152π/119)<.995173. Below the band use |K'|≤(128/1275)u, giving cost <.000077 plus 24a. Above it set U=.999L³ and use the HSW bound N_both(T)≤.5 T log(T+2) and log(T+2)≤L/2+1+log u. Since L/2+2+log U≤L, integration gives at most
[4L/U+52L/U²+(676/3)L/U³]/(2D)<.001604.
Total <.996855. The same verified prefix, main >.999999, prime-power cost <.000006 and trivial-zero cost <.000001 give all Andrica. This replaces 19/80 with 31/125, and the actual zero-sum bound remains the unresolved premise.

## Cross-repository joins
* [Intrinsic path joint autocorrelation THM2528](../04-computation/lrc14_intrinsic_path_joint_autocorrelation_thm2528.py): retain overlap counts as a function of the lag, then take a spectral square rather than an aggregate marginal.
* [Guarded coverage exact rational Poincaré audit](../05-knowledge/results/guarded_coverage_20261023/AUDIT.md): the two-form chart is an exact rational elimination problem, rather than selecting by empirical spectral plots.
* [Folded tilts: exact low-mode cutoff is not optimal for Sobolev smoothing](./littlewood_folded_tilt_random_beats_dyadic_sobolev_20261212.md): optimization must match the functional actually used by the theorem, not adjacent low-mode criteria.
* Gauss's unequal-child box gate reduces absolute derivative cost by varying shape. Our correlation chart targets a stronger premise reduction: only the positive zero-sum side is charged.
