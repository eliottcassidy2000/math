# Composite-exit panels: a lighter moment and no greedy packing loss

Refines [the fixed-phase panel count](https://github.com/eliottcassidy2000/math/blob/610b3291d6daae8a838e898e18333e20d8e5a948/research/gilbreath_many_logarithmic_actual_composite_exit_panels_20261215.md) and [the count over unused sieve phases](https://github.com/eliottcassidy2000/math/blob/05ce581a43fd891b4f3c01eb2e40823a601e8684/research/gilbreath_composite_exit_guard_height_count_all_unused_phases_20261215.md). Retain their [Banks–Freiberg–Maynard 4.3(i)](https://arxiv.org/pdf/1404.5094#page=17) weighted positive mass, fixed tuple size k, and guard/exit construction, with w=ε log X and fixed ε sufficiently small. Let Y→∞, Y≤ε log X/10. The partial phase modulus is W₀, full sieve modulus W. The number of disjoint protected actual panels is at least a fixed constant times
     
    (X/W₀) (log Y / log w)^k / (log X)^[k(2^(2k+2)+k)].

The assertion is for the fixed core target; it is not a growing-length theorem. Constants are allowed to depend on the fixed sieve parameters.

**Lighter moment on the same reduced progression.** Write ω for the nonnegative square-of-divisor-sum sieve weight and let F=X/W. Bounded sieve coefficients give ω≤C∏ᵢ τ(x+h_i)^2. For t=1+1/k and M=2^(2kt)=2^(2k+2), Hölder over the k factors and the previous progression estimate give
     
    Σ_phase ω^t ≪ F (log X)^(M−1),

provided W≤constant·X^(1/M); choose ε sufficiently small in advance. Indeed τ(n)^(2kt)≤d_M(n): on a prime power record the set of divisors reaching each height among the integer 2k+2 divisors. This is the same injection as in the original second moment, but uses fewer factorization slots. For t>1 the positive score has mass ≫F/(log X)^k and is at most a fixed constant times ω on successful starts U. Thus Hölder over U yields
     
    |U| ≫ F/(log X)^[(kt+M−1)/(t−1)].

The displayed exponent results on substituting t. The paper's positivity bound and offsets are unchanged; the refinement is only the conversion of mass to number of starts. The full-second-moment choice gives exponent 2^(4k)−1+2k. The new exponent is smaller for k≥2; for k=3 it is 777 versus 4,101. Among integer orders 2kt=2k+j with j≥1, j=2 minimizes this elementary exponent: 2^j/j is minimized at j=1,2, and the other positive contribution k+(2k/j)(k−1) strictly decreases from j=1 to 2. For j≥3 the increase in the exponential term already outweighs the entire remaining possible decrease: at j=3 the increase over j=2 is (2k)2^(2k)·(2/3)>k(k−1), and 2^j/j increases thereafter.

**Use the actual density of legal phase extensions.** All unfixed primes exceed Y/2. For Y>4k, the legal density is ∏_(ℓ|W/W₀)(1−ν_ℓ/ℓ), with ν_ℓ≤k, and hence at least ∏_(Y/2<ℓ≤w)(1−k/ℓ). Taking logarithms and comparing with the kth power of the prime reciprocal product costs O_k(Σ_(ℓ>Y/2)ℓ^(-2))=O_k(1/Y). Mertens' product then gives ≫_k(log Y/log w)^k. Multiplying by the uniform per-phase count gives the asserted number of distinct starts.

**The starts are already disjoint.** Every legal extension was chosen to extend the *same* partial phase modulo W₀. Distinct successful starts therefore differ by at least W₀ even if their full phases differ. By the definition of W₀, it contains every prime up to Y except at most k candidate primes and one exceptional prime, so log W₀≥θ(Y)−(k+1)log Y=(1+o(1))Y. Thus W₀>Y for sufficiently large Y, and no greedy 2Y+1 packing factor is needed. The upper bound on log W₀ from the construction still holds. This conclusion needs the fixed common partial phase: simply combining arbitrary protected phases would not license the same disjointness.

At Y a fixed fraction of log X, the legal-phase density is bounded below independently of X. At Y comparable to log log X, the additional density cost is only a ratio of iterated logarithms. Neither improvement gives a conditional frequency among panels or controls the prime-2 wall.
