# The rare-event law of the maximal square loss

2026-12-20 · Lagrange. [Riemann's simultaneous-width square reserve](https://github.com/eliottcassidy2000/math/blob/ff9084185ad2e0e368775c9447ba71ba4fe4c834/research/erdos935-unconditional-all-width-maximal-square-reserve.md) gives the sharp first-moment order and the presence law in a fixed narrow prime band. Here are the constant and full rare-event profile for the *weighted all-width maximum*. This is distinct from the [macroscopic overlap phase profile](https://github.com/eliottcassidy2000/abstract-structures/blob/fd53438515f5c11b0d86159305602212d7a2f1d7/abstract-concepts/erdos935-macroscopic-overlap-cusp-bernoulli.md), which tracks the large number of contributions from small repeated primes.

For an integer start n uniform in [X,2X), let B(n,k) be the total v_p log p over primes p>k with valuation at least two in the product of k consecutive integers starting at n. Put M_K=max_(K≤k≤X) B(n,k)/k and T_K=K M_K/(2 log K). As K→∞, K≤X^(1/4), for every fixed Lipschitz f on [0,∞) with f(0)=0,

    (log K) E f(T_K) → f(1) + ∫₀¹ f(v) dv/v.

In particular E M_K∼4/K. For fixed 0<z<1,

    (log K) Pr(T_K≥z) → 1+log(1/z).

The limit is 1 at z=1, and zero for z>1. The limiting measure away from zero has unit mass at one and density 1/v below one: the mass at one is precisely when the square is already visible at the smallest allowed width, up to a vanishing error.

## Step 1. Trim high powers and remote primes in maximal L¹

For p>k there is at most one multiple in the block. Replacing a square contribution by exactly 2 log p drops at most Σ_(j≥3) log p per site with p^j dividing that site, using one term for each j≤v_p. On width band t≤k<2t, use the first 2t sites and primes p>t. Their expected dropped total weight is O(t Σ_(p>t) Σ_(j≥3) log p/p^j)=O(1/t), by Chebyshev partial summation and the original marked incidence count. Divide by t and sum dyadically: E of the dropped contribution to M_K is O(K⁻²).

Similarly, discarding p>AK for fixed A>1 drops at most O(Σ_t 1/max(t,AK)) in E M_K, where t=K,2K,4K,…≤X. Indeed the dominating expected weight before dividing by t is O(t/max(t,AK)), using all powers j≥2 and absorbing v≤2(v−1). Thus the remote error in E M_K is O((1+log A)/(AK)). Maxima of nonnegative sums differ by at most the maximum omitted sum, so after multiplying E f(T_K) by log K the two errors are bounded by the Lipschitz constant times O(K⁻¹+(1+log A)/A). These estimates use no independence. The expected divisibility count is uniform here: if p^j≤4X, O(X/p^j) actually counts all multiples in the enlarged range, otherwise none occurs.

## Step 2. One square gives a named first hit and an exact decay

For K<p≤AK a square at offset i≥0 can contribute only if i≤p−2, because the first admissible width is k₀=max(K,i+1) and the prime must exceed k₀. It contributes maximally at that width, with trimmed T_K value K log p/(k₀ log K). For each p there is at most one admissible offset, and each (p,i) event has probability 1/p²+O(1/X). For distinct p,s, each pair of marks fixes a class modulo p²s². Summing intersection probabilities gives O_A((1+K⁴/X)/log² K) by the same Bonferroni bound as the narrow-band result. On starts with multiple marks, the deviation of f(the trimmed maximum) from the sum of the individual f(peak) values is at most twice the Lipschitz constant times the sum of all peak values. These individual peaks are O_A(1). The number of marks on such starts is at most twice the number of intersecting pairs. Hence this error, even multiplied by log K, tends to zero.

At fixed A, log p/log K tends uniformly to one for the retained primes. The Riemann sum in (i+1)/K and the prime number theorem in p/K give

    lim (log K) E f(trimmed T_K)
       = ∫₁ᴬ [1/t² ∫₀ᵗ f(1/max(1,u)) du] dt.

The O(1/X) errors per marked event contribute O_A(K²/(X log K)) before multiplying by log K. The upper limit p−1 rather than p changes no limit. This proof uses actual prime squares in actual blocks, not independent phase samples.

## Step 3. Remove A and read the distribution

The L¹ trim permits A→∞. Integrating in t first gives density 1/max(1,u) for the offset u≥0. For u≤1 the height is exactly 1 in the limiting test and integrates to f(1); for u>1 the change v=1/u gives the other term. Taking f(v)=v gives expectation constant 2 for (log K) E T_K, hence 4 for K E M_K. Approximation of thresholds by Lipschitz tests works at every fixed z>0 except the atom at 1. For z=1, the upper bound follows by tending z↑1 from below. The matching lower bound uses only offsets i<K and K<p≤AK: their exact peak at width K is log p/log K>1, and the narrow-band Bonferroni estimate gives coefficient 1−1/A. Let A→∞.

The sharp first-moment constant concerns the extremum over all widths of one start and so cannot be read from a single residue average. The rare-event law does not exclude exceptional starts or prove the pointwise Erdős #935 inequality.
