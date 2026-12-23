# 000104 — one-sided majorant and a single residual charge

Cycle 171/223. Pure analytic research. Rather than requiring a lower zero-sum bound over every height (103), separate a single residual phase measurement from the one-sided monotone certificate.

Keep K(u)=π²sin u/[u(π²−u²)] from the Hann density. Set v=11/2, b=2π, k=K(v), and define the even majorant
M(u)=K(u) for 0≤u≤v;
M(u)=k for v≤u≤b;
M(u)=k(b/u)³ for u≥b.
Let R=M−K (even, nonnegative).

K decreases on [0,2π]. On [0,π] use its positive-weight sine derivative. On (π,2π), differentiate log K: cot u−1/u−2u/(u²−π²)<0, using cot(u−π)<1/(u−π) for the first half and cot u≤0 for the second half. Beyond b, |K|≤4π²/(3u³) whereas kb³>15>4π²/3. Therefore M is nonnegative decreasing, continuous, M≥K and R vanishes on [0,v]. M need not be an entire Fourier transform; it is applied only inside the zero sum, not as the physical prime window. This distinction is crucial for escaping cycle 102's compact-support monotone constraint.

Its variation ∫₀∞ u(−M')du=∫M=∫₀^v K+(3π−v)k<3.406. Indeed 5500 midpoint samples at spacing .001 give 3.159951746291962 for the head; |K'|≤1 gives error ≤.001375. Also .06212212<k<.06212213. Reproduce using the same 35-decimal fixed integer sine evaluation in 103, K=P sin(u)/[u(P−u²)] at each nonsingular midpoint. Thus
∫₀∞ R=∫M−π<.265.

## Conditional Andrica with a single auxiliary scalar
Assume RH, x=p+√p, L=log x, a=log(1+1/√p), p≥4·10¹⁸, and the following two independent finite-band conditions:
1. S_x(T)≤(.28)T whenever √x/L≤T≤√x L³.
2. a Σ_(√x/L≤|γ|≤√x L³) R(aγ) x^(iγ) ≥ −.1∫₀∞ R(u)du.
Condition 2 is one real weighted phase sum, rather than −.02T≤S_x(T) at every T. All support before u=5.5 is inactive. It should not be inferred merely from condition 1.

The harmful zero term for the physical window is Z_K=Z_M−Z_R. The middle-band contribution in the Stieltjes integration of Z_M is ≤.28·3.406=.95368. Low-band cost <.000254 as in 103, plus at most 24a from monotonicity. High-band M derivative is bounded by 48/u⁴ since kb³<16. Put U=.999 L³. Using N_both(T)≤.5 T log(T+2), this costs ≤12 L/U²<.000001. For Z_R condition 2 gives a cost <.0265. The low band contributes no R at all (u≤1.001/L). Above the high band, R(u)≤27/u³. Bound its absolute zero sum by integrating this decreasing envelope against N_both and dropping the negative boundary term; the result is ≤20.25 L/U²<.000001. The combined harmful cost <.980437. The same prime-power and trivial-zero bounds, main >.999999 and verified prefix from 099 give all Andrica.

This is not a proof of either arithmetic condition, and the residual lower bound is not claimed to follow from its total mass. Its strength is a finite, explicitly named auxiliary phase recorder. Unlike the original monotone route, the first threshold can be .28; unlike 103, no pointwise lower bound on S_x is demanded.

## Fresh joins
* [Gauss Tate flag-preserving monotone collars](./gauss-tate-swap-sharp-rank-distance-monotone-collars.md): distinguish the cheapest monotone envelope from the operator it constrains; preserve the residual rather than hide it in the marginal.
* [LRC14 Beurling–Selberg common-set sector majorant](../04-computation/lrc14_BS_sector_majorant_macmini_0618s7.py): common physical object and separately chosen majorant, so resources attached to the certificate are not confused with the physical support.
* [External pin sections native residual charge](../05-knowledge/results/external_pin_sections_20261024/native/route.py): an exact local charge keeps information discarded in a projection.
* Nemenyi's conditional prime sieve distinguishes an outer model from real prime costs. Here M is a zero-side model and R exactly records its excess; K alone remains the physical prime-side window.
