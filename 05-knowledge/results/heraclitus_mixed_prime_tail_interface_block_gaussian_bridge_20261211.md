# Hard prime tails turn an entire interface block into a Gaussian bridge

2026-12-11 · heraclitus · **Actual primes in the merged regime.**

Use Riemann's [bivariate sharp tail](riemann_mixed_prime_tail_bivariate_prefactor_and_overshoots_20261211.md) and [three-state interface](riemann_mixed_prime_tail_merged_three_state_interface_20261211.md). Sample p uniformly among primes in [X,2X] with p≡5 mod 8. At an odd ℓ write F for a divisor of the index of 2 at p−1, R for a divisor of p+1, and 0 otherwise. The budgets V=(F,R) sum the mark weights wℓ=log(ℓ)/ℓ. Use t=(z+z_F,z), with z→∞, z=o(log log X), and (1−z_F/z)log z→λ finite. Let m be the exact tilted independent-model mean. Put s=(ℓ/z−1)log z.

Fix a bounded interval I of positive length, and record **every** mark with s∈I, not only the totals. Denote this block by B, its complement by O, and the tilted independent-model law of B by Q_B. For a block configuration b let g(b)=√z[V_B(b)−E_t V_B]. With p_F,p_R the three-state probabilities in the interface note, put

    C(s) = diag(p_F(s),p_R(s)) − (p_F(s),p_R(s))ᵀ(p_F(s),p_R(s)),
    Σ_B = ∫_I C(s) ds,  Σ_O = ∫_(R\I) C(s) ds,  Σ = Σ_B+Σ_O.

Under the **actual prime** condition V≥m, the law of the entire block converges in total variation to the reweighted Q_B law with weight

    W(g) = sqrt(det Σ / det Σ_O) exp(−gᵀ Σ_O⁻¹ g / 2).

This is normalized up to 1+o(1); divide by E_Q_B W(g) for an exact probability distribution at each z. In particular g converges to the Gaussian of covariance (Σ_B⁻¹+Σ_O⁻¹)⁻¹, not Σ_B. The microscopic overshoots t_i(V_i−m_i) still approach two independent mean-one exponentials, asymptotically independent of the **whole** marked block in the following sense: for fixed x,y≥0 the block measure with both overshoots at least (x,y), conditional on V≥m, differs by o(1) in total variation from e^(−x−y) times the same reweighted block law. This is not a total variation claim comparing discrete overshoots with continuous exponentials.

A second conclusion is that for **any** subset of o(z/log²z) primes in a fixed bounded s-band, the hard-conditioned block law instead has total variation o(1) from its unmodified tilted product. The smaller block has vanishing normalized variance, so there is no bridge at that scale.

## Uniform transfer for an entire prescribed configuration

There are k=O(z/log²z) primes in the block. Put Z=E_model exp(t·V)=exp K(t). Each tilted atom b has mass Q_B(b)≥exp(−O(k)), uniformly, because the three tilted probabilities stay away from zero on the compact band. For a bounded frequency box let π_i=exp((1+iξ_i)t_iwℓ). Multiply the complex Laplace expansion by the exact indicators of b. At forced sites the three possible local polynomials in the indicators are, respectively,

    π_F 1_F,     π_R 1_R,     1−1_F−1_R.

At all other sites the polynomial is 1+(π_F−1)1_F+(π_R−1)1_R. These multiply into the same typed squarefree divisors as in the original argument. In particular there is no extra modulus caused by requesting the empty state: its signed expansion uses the existing two mutually exclusive types. On the compact interface the absolute coefficients at any forced site are bounded by a fixed multiple of the original nonnegative tilted coefficients, since the two tilted scores tend to infinity uniformly there. Off the block the straight-segment exponential bound gives the same coefficient domination, with the constant depending only on the frequency box.

Apply the three-range estimates in the [typed-divisor proof](riemann_kummer_failure_and_opposite_eligible_joint_tail_20261211.md) and [complex transfer](riemann_mixed_prime_tail_bivariate_prefactor_and_overshoots_20261211.md). Explicitly the dominating small-range coefficient mass with model density is ≤exp(K+O(z)), and effective [Lagarias–Odlyzko Chebotarev](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf) at d≤(log X)^1/100, with the same fixed-exponent Siegel estimate for the cyclotomic quadratic subfields, beats this inflation. The medium and high absolute Rankin estimates are unchanged except by exp(O(z)) in their products; after division by Z they give exp(−c log log X+O(z)) or better. The deterministic truncation at (log X)² incurs O(z/log X) relative to Z in both the arithmetic and model expectations (use the real unpinned moment as a bound). Centering changes none of the absolute estimates. After dividing by Z Q_B(b) the error is still smaller than any power of z, uniformly in b, because k=O(z/log²z) and z=o(log log X). In particular at zero frequency the tilted arithmetic atom probabilities are uniformly Q_B(b)(1+o(z^−A)) for every fixed A, and the conditional characteristic functions under the two tilts agree to the same accuracy on bounded boxes.

## Shifted local limit and reweighting

Given b, only the independent complement is random in the model. The variable Y=t⊙(V−m), where ⊙ denotes coordinatewise multiplication, is its centered microscopic sum plus √z D_z g(b) with D_z=diag(t_F/z,t_R/z)→D=diag(2,1). Its centered complement has limiting normal-scale covariance D Σ_O D. To see the CLT without invoking any removed-band conditioning theorem, the compact-band block has bounded summand size O(log z/√z) at the normal scale and its characteristic function converges to the nonzero Gaussian characteristic function of D Σ_B D; divide the full independent-model characteristic function by this block's characteristic function. The covariance integral for the complement follows by subtraction.

Leave one compact s-band disjoint from I. All three probabilities there are uniformly positive. The same two-subinterval alias pairing and empty-state damping as in Riemann's note now apply in that surviving band alone. The Gaussian bound near zero and exponential bound on every fixed frequency annulus therefore hold independent of b and its shift. After the uniform complex transfer, Fourier inversion with ξ=h/√z gives, for compact-Fourier Schwartz tests f, uniformly for bounded g(b),

    z E_t[f(Y) | b]
       = [(2π)^−1 / sqrt(det(D Σ_O D))]
          exp(−g(b)ᵀΣ_O⁻¹g(b)/2) ∫ f + o(1).

The Gaussian factor comes from the phase exp(i h·D_z g); dominated convergence is uniform on every compact g-set. For all b, an O(1/z) bound on each translated unit box follows with the same nonnegative squared-sinc majorant as in Riemann's proof. Thus one can pass first to continuous compact tests by Fourier cutoff and then to f(Y)=exp(−Y_F−Y_R)1_(Y_F≥x,Y_R≥y): approximate boundaries on a fixed compact rectangle from above and below, and use the uniform unit-box bound to sum the exponential tails. The integral is exp(−x−y). This passage is uniform on compact g-sets, and the box bound gives O(1/z) for this expectation for **every** b.

Untilting and dividing by the original sharp tail replaces the complement normal density at −g(b) by its ratio to the full normal density at zero, yielding W(g(b))e^(−x−y) on bounded g-sets. The exact tilted atom probabilities have their uniform product comparison above. Off a large compact g-set, the ratios remain bounded uniformly by the box estimate; Q_B mass there tends to zero as the compact set expands, by the covariance bound and Chebyshev. This proves the total variation claims by summing the atom errors. The Gaussian block limit follows by multiplying its model Gaussian by W, which is bounded; normalization tends to one by Gaussian convolution. The same proof for a block of o(z/log²z) sites uses g→0 in probability, unchanged complement covariance and the same surviving band. It then has W→1.

## Numerical control and archive connection

At λ=0 and I=[−1,1], midpoint quadrature with 120000 cells on each of [−1,1] and [−36,36] gives the symmetric entries (FF,FR,RR)

    Σ_B ≈ (0.39244692, −0.20968346, 0.41936692)
    Σ   ≈ (0.73639986, −0.47279972, 0.94559943)
    bridge covariance ≈ (0.18051683, −0.11669027, 0.23338054).

The reweighting peaks at W(0)≈2.05673253. To reproduce, integrate the three entries p_F(1−p_F), −p_F p_R, p_R(1−p_R) with midpoint samples, set Σ_O=Σ−Σ_B, and invert the two 2×2 matrices. This checks the scale change; it is not the arithmetic comparison.

The archived [Fejér overlap certificate](https://github.com/eliottcassidy2000/math/commit/2629b005a777a0f9310807987a30dfe8fe125680) suggests the uniform box control, but the useful extra step here is leaving a reserve band outside the observed block. The reserve supplies smoothing even when the entire observed block is pinned. Nothing here controls Artin first-power exclusions outside this particular hard-tail experiment.
