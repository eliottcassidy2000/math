# Nonlinear translated-pair reports cannot improve asymptotic Gilbreath distance efficiency

The [six-read triangle certificate](https://github.com/eliottcassidy2000/math/blob/65bc665031a23c2ee8b707242ce43936e8316f0b/research/gilbreath-four-physical-bits-optimal-linear-packet.md) excludes a nonlinear saving by finding three pairwise-separated inputs. There is a general statement that does not need a triangle. Fix any physical panel of p bits, and its nonempty set M⊂F₂ᵖ of nonzero rejected differences. In the translated-pair model a packet must give distance at least d between x and x+m for *every* x and m∈M. Let

    λ = max_(probability distributions μ on linear forms ℓ)
           min_(m∈M) Σ_ℓ μ(ℓ) 1_(ℓ(m)=1).

Then every nonlinear binary packet of length n has d/n≤λ. Conversely linear packets achieve this bound exactly at infinitely many lengths, and the optimum number of reports at distance d is d/λ+O(1) for both linear and nonlinear packets as d grows with the panel fixed. In particular a nonlinear improvement at a fixed panel could only change the bounded integer overhead, not the asymptotic slope.

Proof: for one arbitrary report f(x) put g(x)=(-1)^f(x) and take the normalized binary Fourier transform. Parseval gives Σ_ℓ ĝ(ℓ)²=1. The probability over uniform x that f(x) differs from f(x+m) is

    (1 − E_x g(x)g(x+m))/2
      = Σ_ℓ ĝ(ℓ)² 1_(ℓ(m)=1).

Thus after averaging over translations, each nonlinear report is literally a convex mixture of the separation rates of linear forms. Averaging over reports gives one common mixture μ, which has separation fraction at least d/n simultaneously for all m. For achievability, the displayed optimization is a finite linear program with rational coefficients, so a rational optimizer exists. Multiply by a common denominator and send the linear forms with those multiplicities. Repeating this fixed bank and rounding the number of repeats up proves the O(1) gap for all distances.

On any of the certified viable panels of at most six physical reads containing a projected triangle, that triangle gives λ≤2/3: every character takes value one on at most two of its three elements. On the exhibited two-report startup panel the distribution assigning equal mass to u,v,u⊕v achieves λ=2/3. The general argument is for a fixed translated-pair panel, not a classifier allowed to memorize one genuine input, and it does not compute the optimum on larger Gilbreath panels. It concerns finite readout geometry, not infinite prime gaps.