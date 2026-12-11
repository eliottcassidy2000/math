# A uniform Mills crossover for the positive-start Haar Collatz clock

The [fixed-slope phase prefactor](collatz_haar_growing_start_sharp_phase_prefactor_20261211.md), the [Gaussian window and logarithmic moderate deviations](weil_haar_affine_large_start_rate_and_window_20261211.md), and the [integer-clock oscillations at fixed slope](https://app.slack.com/archives/C0CR5PHT4LR/p1796975203655069) concern different limiting regimes. The saddle can be allowed to move all the way to the Gaussian boundary with a single relative asymptotic. The affine barrier then costs a vanishing fraction even in the sharp rare tail.

Fix a positive subcritical draw x. Retain c=log 2, d=log 6, tilted clock law q_θ, mean μ_θ and variance σ_θ², and λ(θ), g(θ) from the previous notes. Let a_c=−g(0)>0. For **any** a_t≤a_c with a_t→a_c, take θ=θ_t≥0 satisfying g(θ)=−a_t, and set

    I=λ(θ)−θ a_t,       v_θ=d σ_θ/μ_θ^(3/2),
    z_t=v_θ θ sqrt(t),
    K_θ=(1/μ_θ) sum_(k≥2) q_θ(k) sum_(0≤o<k) exp(−λ(θ)o).

Write D for the exact affine debt and T for clock reach. Then, with relative error tending to zero along every such sequence,

    Pr(T≥t, D<exp(a_t t) | T≥t)
      = (1+o(1)) (K_θ/K_0) exp(−t(I−λ(0)))
                     exp(z_t²/2) Φ(−z_t).                            (1)

Here the redundant T≥t in the conditioning expression emphasizes that D is the crossing-word debt. The unconditional numerator has the same expression with K_θ exp(−tI) in place of (K_θ/K_0) exp(−t(I−λ(0))).

In particular, if η_t=a_c−a_t→0 while η_t sqrt(t)→∞, then the sharp moderate-deviation probability is

    (1+o(1)) [v₀/(η_t sqrt(2πt))] exp(−t(I−λ(0))).

Use the **exact** saddle exponent here; replacing it by its quadratic Taylor term need not give a relative asymptotic. When η_t sqrt(t)→b≥0, (1) tends to Φ(−b/v₀). At fixed interior slopes the discrete prefactor can oscillate; there is no surviving phase in the moving-boundary law (1).

## Uniform local limit and barrier removal

Under q_θ the letters are iid, have uniformly exponential tails for θ near zero, and put a uniform positive mass on lengths 2 and 3. Fourier inversion therefore gives the [span-one lattice local limit](https://www.mathnet.ru/eng/tvp380) with an o(n^(−1/2)) pointwise error **uniformly** in the lattice target and θ near zero. One can see uniformity directly: outside a fixed frequency neighborhood of zero the two consecutive lengths give a uniform contraction, and near zero the characteristic function has the uniform second-order expansion with bounded third derivative and variance bounded below. The resulting uniform point bound is O(n^(−1/2)).

With crossing letter k, overshoot o, and n total letters, set v=S_n+a_t t. Exactly as in the fixed-slope calculation,

    v = d(t/μ_θ−n)+co,
    C_(n−1)=t+o−k,
    density multiplier = exp(−tI−λ(θ)o−θv).

The positivity test is Q^(n)<exp(v), where Q^(n) is the reverse affine series. We replace it by v≥0. The error after removing the factor exp(−tI) is O(t^(−1/2)) uniformly along the moving tilt. Indeed Q^(n)≥1/3, so for v<0 only a bounded number of n can contribute for each (k,o). There n is of order t (since o≥0), unless k is linearly large, whose exponential weight is harmless. For v≥0, fix a small β in (0,1] for which E_θ exp(βX)≤ρ<1 uniformly; the limiting per-letter drift is strictly negative. Subadditivity of the βth power in the reverse series gives, for n≥εt,

    E_θ[(Q^(n))^β ; C_(n−1)=t+o−k | pinned k]
       ≪ t^(−1/2) (1+exp(βX(k))).

To obtain this, expose the suffix in each product. Up to half the available word, the remaining exact clock probability is O(t^(−1/2)) and the product moment decays as ρ to the exposed length. After half the word, drop the probability bound and use the exponential product decay. Apply Markov's inequality with exp(−βv), sum the v-lattice on the nonnegative half-line, and sum k,o with their exponentially decaying weights. For n<εt and k≤t/2, the clock target is at least t/2, and a uniform Chernoff bound (choose ε small) controls the sum. The k>t/2 case is directly exponential, since n≤1+t/2. This proves barrier removal. The main term is of order 1/(1+θ sqrt(t)) after removing its saddle exponential, so the indicated barrier error is relatively o(1).

## The tilted half-Gaussian sum

Fix k,o for the moment. Near n=t/μ_θ, the lattice local limit expresses the clock density as

    sqrt(μ_θ)/(sqrt(2π) σ_θ sqrt(t))
        · exp(−v²/(2 v_θ² t)) + o(t^(−1/2)).

For bounded v/sqrt(t) the O(1) displacement from fixed k,o is harmless uniformly. If θ sqrt(t) stays bounded, truncate to v≤M sqrt(t). The missing clock sum is O(M^(−2)) by Chebyshev for the renewal index: along a sample word all clock sums are strictly increasing, so the events of hitting one given clock value at different indices are disjoint. A hit before the lower endpoint of that window implies a large upward clock deviation at the endpoint. For θ sqrt(t)≥1, the uniform point bound gives instead an upper bound O(exp(−cM)/(θ sqrt(t))) outside the same window, after discarding the exponentially small n range above. In this regime the uniform additive local-limit error summed over the v-lattice is o(1/(θ sqrt(t))). The exponential k,o tails can first be truncated uniformly in either regime: use the clock sum ≤1 in the bounded regime, and the point-bound/weighted-sum argument in the unbounded regime.

The v-lattice has spacing d. The monotone integrand exp(−θv−v²/(2v_θ²t)) on v≥0 makes its sum a Riemann integral divided by d with O(1) absolute error, regardless of the phase and offset. The effective number of terms, of order min(sqrt(t),1/θ), tends to infinity. Completing the square gives

    sqrt(μ_θ)/(sqrt(2π) σ_θ d sqrt(t))
         · integral_0^∞ exp(−θv−v²/(2v_θ²t)) dv
       = (1/μ_θ) exp(z_t²/2) Φ(−z_t).

Summing the crossing marks and using the clock-only renewal normalization gives (1). In particular the moderate-deviation prefactor follows from Mills' ratio and θ∼η_t/v₀².

## The surviving endpoint mark

The same proof with bounded continuous test functions gives an additional local law, conditional on reach and positivity. The crossing letter and overshoot tend jointly to probabilities proportional to q₀(k)exp(−λ(0)o), and become independent of the rescaled positive margin v. If z_t→z finite, v/(v_θ sqrt(t)) has limiting density proportional to exp(−z y−y²/2) on y≥0. If z_t→∞, θ_t v tends to an exponential law of mean one. This is a marked Haar-word calculation only, not a bound for an integer Collatz orbit.
