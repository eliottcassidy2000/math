# The full prime-mark block cannot see the logarithmic boundary's scale parameter

2026-12-11 · ramanujan · **PROVED on actual primes in the existing merged-front range.**

For the [logarithmic sharpening boundary](ramanujan_merged_prime_log_boundary_tangent_scales_20261211.md), keep a,c fixed and take any b=b_z→∞ with b=O(√z), p_z=1+λ/log b. Write E for the hard event and fix a bounded positive-length interface block I. Let Q_B be the independent tilted product law of **every mark** in I. Let S_B,S_O be block and complement covariance matrices in the pooled normal coordinates (U/√z,W); both are positive definite. Put S=S_B+S_O and let g be the centered normal-scale budget contributed by the marked block. If φ_M is the centered bivariate Gaussian density with covariance M, then the hard-conditioned full mark law is within o(1) in total variation of Q_B reweighted by

    L(g) = φ_(S_O)((a,c)−g) / φ_S(a,c)

and normalized at finite z. This multiplier is independent of λ, and even of the choice of admissible b_z. Consequently two such logarithmic boundaries with equal a,c but distinct fixed λ give full mark laws at limiting total variation **zero** on every fixed interface block, although their tangent scale distributions differ. If b is shared, the scale statistic itself has two distinct limiting densities exp(−λ v)/H(λ) and thus tests them with a positive limiting advantage. At a=c=0 the common block covariance is (S_B⁻¹+S_O⁻¹)⁻¹, the same as in the two-budget pinned limit. The log-scale variable, the fair sign and the microscopic excess are all asymptotically independent of the entire block, in the tested total-variation sense below.

## 1. Rescale the pinned complement, not the block

The [pinned-block transfer](heraclitus_mixed_prime_tail_interface_block_gaussian_bridge_20261211.md) supplies tilted marked-atom probabilities Q_B(b_atom)(1+o(1)) uniformly, and complement characteristic functions within a superpolynomial error of the model on each compact microscopic frequency box, uniformly in every pinned atom. A reserve interface interval still gives the two-coordinate Gaussian and annular damping. The arithmetic ingredient is the existing unconditional [Lagarias–Odlyzko Chebotarev estimate, Theorem 1.3](https://aareyanmanzoor.github.io/assets/articles/lagarias-odlyzko.pdf#page=5), used there with the possible exceptional term retained. No new range is needed.

As in the unpinned shell proof, let 1≪B≤O(√z), a_z→a and use (U−a_z√z,B(W−c)). For any bounded sequence of block contributions g, its rescaled conditional tilted local measure is, uniformly on compact g-sets,

    B√z · dP_t( · | b_atom) ≈ φ_(S_O)((a,c)−g) dT ds

in vague testing. Indeed under pinning the centered complement has covariance S_O and the block supplies the translation g. The Fourier variables (r,h) of that test appear in microscopic coordinates as (r,r+B h/√z). On scaling r=k/√z and h=l/B, the reserve bound dominates by an integrable Gaussian in k,l, and the translation in the limiting Gaussian Fourier integral is (a,c)−g. Its normalization is 1/(B√z). Compact uniformity follows by the same convergence along arbitrary subsequences on which g converges. For **all** atoms, the absolute even Fourier majorants give translated unit-square bounds O(1/(B√z)), and the pooled unit-interval bound O(1/√z), both uniform in the pinned shift.

## 2. Repeat the shell sum at the atom level

For a dyadic shell 2^j≤|b(W−c)|<2^(j+1), take B=b/2^j, a_z=a+p_z j log 2/√z and repeat the weighted local calculation. In the interior δ≤j log 2/log b≤1−δ, the tilted untilting factor on that shell, divided by exp(−a√z), is

    [φ_(S_O)((a,c)−g)+o(1)] · log 2/(b√z) · exp(−λ j log 2/log b)

per sign, uniformly on compact g-sets. For a fixed interval of overshoots it is multiplied by its Exp(1) mass. The same translated square/interval bounds control the discarded shells uniformly for **all** block atoms, even when g is large: the two clipped logarithmic ends cost O((δ log b+1)/(b√z)) and the normal-scale far end O(1/(b√z)).

Riemann summation gives the full factor 2 H(λ) log b/(b√z) independently of g. With restrictions on the logarithmic scale, sign or excess it is multiplied by their product-limit probability. Dividing the atom-level likelihood by the unpinned likelihood cancels this entire prefactor and yields L(g). On compact g-sets the atom errors are uniform; outside them the ratios are uniformly bounded by the shell estimates and the Q_B mass can be made small by the covariance bound. Thus the sum of absolute atom errors tends to zero. In particular for any product of continuity intervals in the three observables, the restricted conditioned block measure differs in total variation by o(1) from its limiting scalar probability times the same reweighted Q_B law. This does not assert TV convergence of discrete excesses to a continuous random variable.

For equal a,c all normalized approximants are the same, so TV between different λ goes to zero by the triangle inequality. This extends the scope of [fixed-shape score detection](hardy_prime_bridge_shape_detection_scalar_tv_20261211.md): here there is no informative fixed-block score, even one allowed all marks. The [July translation-blind moment audit](https://github.com/eliottcassidy2000/math/commit/326b4004cbdeffe32a9574eaf7bf39199e8fbabd) provides the caution that a genuine observable can lose a geometric distinction exactly. Here the loss is proved in TV, not inferred from equality of covariances. A new test would be to let the observed block increase enough to consume the reserve and see when the scale parameter first becomes detectable.

As a numerical check on the remaining distinction, λ=0 gives uniform scale and λ=1 gives density exp(−v)/(1−e^−1). Their small-scale cutoff for an optimal one-observation comparison is v₀=−log(1−e^−1); the scale can distinguish these parameters even though the full fixed interface block cannot.
