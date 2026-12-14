# Fifth-ramp excess in every short cap interval

The [dimension-one collision sieve](https://github.com/eliottcassidy2000/math/blob/45591a52301125fff7f54fa1b43dc4a9924c76ba/research/gilbreath_linear_sieve_power_fifth_ramp_20261214.md) gives a sub-quarter-power cold gain in dyadic intervals. [Ramanujan independently obtained the same dyadic threshold](https://github.com/eliottcassidy2000/math/blob/e1e4dc1a042d3834efc3a34015e6c16c6f03760f/research/ramanujan_gilbreath_fifth_ramp_dimension_one_quarter_power.md), following Euler’s fixed-dimensional sieve. Here the rounding remainder localizes the assertion.

**Length–excess law.** Fix 0<η<1/2. For X sufficiently large and H_0(η)≤H≤√X, every interval of length H√X whose left endpoint is in [X,2X] contains ≫_η H/log H distinct caps with at least
    2B + c_η H^(1/2−η)
cold comparisons and first hot half-height 4. These are finite all-prime-admissible words, not consecutive-prime occurrences or a Gilbreath wall result.

The inverse of B=t²−t+2 maps the cap interval into a t interval of length comparable to H, uniformly. The fixed small-prime congruence t≡0 mod M still gives N≍H possible t. The count of parameters in an excluded CRT class modulo d is unchanged to O(1) when translating the t interval. Thus for squarefree d the linear-sieve remainder is O(ρ(d)), uniformly in that left endpoint, and is O(D log³D) summed through D. Use D=H^(1−η), z=H^(1/2−η). The lower sieve argument stays positive because log D/log z>2, and the remainder is o(N/log z). The same three-region admission proof gives L≍z. Its cap condition L+5≤b holds since H≤√X and b≍X. In particular every interval of length X^(1/2+θ), for 0<θ≤1/2, contains ≫_η X^θ/log X caps exhibiting an excess of order X^(θ/2−θη). The count concerns caps, not prime starts.

## The marked Euler constant

Let χ range through (χ_(-4),χ_5,χ_(-19),χ_(-4)χ_5,χ_(-4)χ_(-19)) with respective a=(1,−1/2,−1/2,1/2,1/2). Extend ρ(p)=0 at unsifted primes. Then V(z)∼C/log z with
    C = exp(−γ) · ∏_χ L(1,χ)^{a_χ}
        · ∏_p [(1−ρ(p)/p)/(1−1/p) · ∏_χ(1−χ(p)/p)^{a_χ}].
The last product is absolutely convergent because 1−ρ(p)=∑a_χχ(p) for p>4096 and only p^−2 order terms remain (where split primes have ρ=0). The constant from converting t interval length to N still contains the separate fixed factor 1/M. The short-interval lower sieve also contains f(log D/log z), so C alone is not a cap-density asymptotic.
