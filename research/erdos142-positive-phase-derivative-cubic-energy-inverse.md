# Quantitative cubic-energy inversion using the positive phase derivative
2026-12-25. Conditional on the square-mean extraction in [the one-clock theorem](https://github.com/eliottcassidy2000/each-problem/commit/6945d66236e2304bf87815a993463d4d241bdbaa), for Erdős #142 let G(t)=t^β P(log₂ t), H=log P, B=β log 2>0, θ=log₂3, Q(u)=3^β exp(H(u+θ)-H(u)), and E=½∫|Q(u+θ)-Q(u)|²du (minus the limiting weighted cube statistic). Put δ_K=min_{1≤k≤K} ||kθ||. Then

    osc H ≪ B/(K+1) + √E δ_K^(−2)      (every K≥1).

The absolute implied constant is independent of β and P. More precisely the sum of inverse fourth powers of the named frequencies can replace δ_K^−4. This is a quantitative inversion *after* the conditional phase extraction, not a proof that E vanishes.

## The positive measure is forced, not assumed

The cover inequality in the one-clock proof gives F(t')≥F(t)−C for all sufficiently large t'≥t. Pass to G(t)=lim λ^−j F(2^j t), λ=2^β>1. Then G is nondecreasing; period extension gives the same conclusion for all positive t. Hence H(u)+Bu is nondecreasing on the lifted line. The continuous periodic H has bounded variation and μ=dH+B du is a **positive atomless** circle measure of total mass B. Its arc discrepancy from B du is exactly osc H: for an oriented arc from a to b of length <1 its signed mass is H(b)−H(a). Further 1≤Q≤4^β by monotonicity and the exact doubling relation. Thus
    ||Δ_θ² H||₂ = ||log Q(·+θ)−log Q||₂ ≤ √(2E).
The missing phase is therefore a positive-measure discrepancy, not an arbitrary oscillating scalar.

## Finite spectral inverse

With Fourier normalization e^(−2πiku), μhat(k)=2πik Hhat(k) for k≠0. Apply Erdős–Turán's interval bound to μ/B: D(μ−Bdu) ≪ B/(K+1)+Σ_{k=1}^K |μhat(k)|/k. This version for atomless positive measures follows from the empirical version by approximating the measure with equal-mass quantile points (their arc discrepancy is at most two point masses), or by integrating Selberg interval majorants/minorants. See [Lerma, (1.4) and §2, with Vaaler's extremal-function construction](https://mlerma54.github.io/papers/appl_of_ef.pdf#page=2). Using Parseval,
    Σ_{k≤K} |Hhat(k)|
      ≤ √(2E) (Σ_{k≤K} |e^(2πikθ)−1|^−4)^½.
The K residues plus zero have pairwise circular separation ≥δ_K. At most two residues can lie in each distance interval [jδ_K,(j+1)δ_K) from zero, up to harmless endpoint constants. Since |e^(2πix)−1|≥4||x||, the sum is O(δ_K^−4) by Σ j^−4<∞. This proves the assertion.

## Three useful rates and a sharpness boundary

If θ has convergent denominator v, take K=v−1 (v≥2); best approximation gives δ_K≥1/(2v). Then osc H ≪ B/v+√E v². Keep the actual denominator list instead of treating small divisors as independent. For any θ with ||kθ||≥c k^−τ, optimize K to get osc H=O_(B,c,τ)(E^(1/(2+4τ))) as E↓0. The elementary inequality |3^k−2^j|≥1 gives δ_K≳3^−K, hence the unconditional-in-θ rate O_B(1/log(1/E)) for θ=log₂3. Rhin's absolute two-logarithm estimate with exponent 13.3 gives the stronger power E^(1/55.2); see the archived [Collatz phase-gate argument](https://github.com/eliottcassidy2000/math/blob/acceb9c0adfd18045b81919f723c6ad12694285a/research/collatz-long-cycle-phase-gated-excursion-density.md), which uses [Simons–de Weger §5, Lemma 12](https://math.deweger.net/papers/%5B35a%5DSidW-3n%2B1-v1.44%5B2010%5D.pdf#page=10) and cites Rhin's Proposition p.160. Here one uses the absolute linear-form bound, not the sign or cycle hypothesis from that application. No claim that 13.3 is the best currently available exponent.

An exact hostile family is H_k(u)=B cos(2πku)/(4πk), for β fixed. Then B+H'_k≥B/2 so every phase meets the monotonicity restriction, osc H_k=B/(2πk). By the mean value theorem (Q lies between 1 and 4^β), E is comparable, with constants depending only on β, to ||Δ_θ² H_k||₂² = (B/(4πk))²|e^(2πikθ)−1|⁴/2. At convergent denominator k, E≪_β k^−6. Consequently **no exponent >1/6** can hold uniformly over this monotone phase class, even for a single fixed irrational θ. For bounded-type θ the inverse exponent 1/6 is attained in order. Large partial quotients can make the countermodel energy still smaller. These are continuous models, not realizations by progression-free extremizers.

## Archive dictionary and next obstruction

- [June LRC torus occupancy reduction](https://github.com/eliottcassidy2000/math/blob/acceb9c0adfd18045b81919f723c6ad12694285a/07-reflections/the-lrc14-endgame-four-agents-one-elementary-discrepancy-kps.md): equally spaced rational orbit cells admit a BV discrepancy estimate. Here it is the positive log-phase derivative that permits interval discrepancy.
- [September Collatz mediant tree](https://github.com/eliottcassidy2000/math/blob/acceb9c0adfd18045b81919f723c6ad12694285a/05-knowledge/results/collatz_mediant_tree_K_20260930.md): the very same |A log 2−j log 3| controls the near-critical affine carry. The fourth power here arises because the cube sees the *second* phase difference before squaring, not because a Collatz trajectory is a progression-free set.
- [Wrapped-clock inverse](https://github.com/eliottcassidy2000/math/commit/75ec874c59c1a93b7f113b0ca21ec9babc3138e4): recovering an object from approximate phase reads needs a regularity sidecar. Positivity of μ supplies it here, whereas arbitrary continuous phases can have fixed-amplitude fast harmonics with arbitrarily small energy.

The exact theorem supplies a quantitative failure certificate: phase oscillation ≥η forces positive energy, with a denominator-dependent lower bound. It neither establishes the square-mean premise nor proves the required vanishing energy for actual r₃ maxima. Next progress requires a progression-specific inequality, not better Fourier inversion alone.
