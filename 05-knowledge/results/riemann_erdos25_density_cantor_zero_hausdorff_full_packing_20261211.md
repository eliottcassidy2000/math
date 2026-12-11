# Erdős 25: a natural-density spectrum with Hausdorff dimension zero and packing dimension one

2026-12-11. A disjoint-prime CRT model gives a set of attainable **natural densities** with Hausdorff dimension zero and packing dimension one. For comparison, the same construction also gives fat and null sets of Hausdorff dimension one, as in [Gauss's independent critical-half-ratio note](gauss_erdos25_critical_half_ratio_fat_thin_density_cantor_20261211.md). All three use moduli with two prime factors, and each modulus has only one nontrivial gcd with any other modulus. This concerns the attainable densities as a set of real numbers, not general existence in [Erdős #25](https://www.erdosproblems.com/25).

## Binary CRT blocks and prime precision

Take pairwise disjoint triples of primes (p_i,q_i,r_i), using moduli p_i q_i and p_i r_i. Write h_i=1/(p_i q_i)+1/(p_i r_i) and ω_i=1/(p_i q_i r_i). The two avoidance fractions are α_i=1−h_i+ω_i and β_i=1−h_i, according to whether the classes agree or disagree at their shared prime. Choices at different i are independent by CRT. For the activated problem only m≤X can hit by X, and a class at such a modulus has at most 2X/m hits. If Σ h_i converges, the tail in the natural density is uniformly bounded by 2Σ_tail h_i. Every assignment has the exact product avoidance density, and every product of these binary choices is attained.

Set b_i=log(α_i/β_i), P=∏α_i>0. The set of densities is P exp(−K), where K={Σ_i ε_i b_i : ε_i∈{0,1}}. We start at a sufficiently large index i₀; discard the earlier blocks entirely.

We may prescribe any positive profile a_i with a_(i+1)≤a_i/2 and realize b_i=a_i(1+O(i^(−4))). For x_i=a_i^(−1/3), choose three primes in [x_i,x_i(1+i^(−4))]. The intervals are eventually disjoint since x_(i+1)/x_i≥2^(1/3). Each contains at least three primes by the [classical exponential-error prime number theorem](https://www.sciencedirect.com/science/article/pii/S0022247X23004638): the main term is on scale x_i i^(−4)/log x_i and dominates the prime-counting error, since log x_i≫i. Then ω_i=a_i(1+O(i^(−4))) and h_i=O(a_i^(2/3)). Expanding log(1+ω_i/(1−h_i)) gives the required precision. The same decay implies Σ h_i<∞.

## Separation survives prime rounding

Let R_i=Σ_(j>i)b_j be the remaining span. The profiles below have a_i=2^(−i) f_i, with f_i positive decreasing. In each case a_i−Σ_(j>i)a_j≥c a_i/i². Indeed the difference is Σ_(k≥1) 2^(−k)a_i(1−f_(i+k)/f_i). The k=1 term suffices: for f_i=1+1/i or 1/i the relative drop is ≫1/i², and multiplying either by a positive nonincreasing factor preserves the bound. The realized error in the difference is O(a_i/i⁴), since a_(i+k)≤2^(−k)a_i. Thus b_i−R_i≥c' a_i/i²>0 at every retained level.

At step i two sibling intervals of length R_i are separated by that gap. The same lower bound applies to any distinct prefix intervals at level i: their first differing stage l≤i contributes its gap, and a_l/l²≥a_i/i². Intersecting the nested interval unions gives K. The intervals shrink, and the binary assignment map is a homeomorphism from the binary product space. In particular K is compact, perfect and nowhere dense.

## Three critical geometries

**Fat Cantor.** Take a_i=2^(−i)(1+1/i). At level i there are 2^(i−i₀+1) disjoint intervals of length R_i, with R_i∼2^(−i). Continuity of Lebesgue measure for the nested unions gives the exact log-coordinate measure L=2^(1−i₀). Thus K has positive measure but empty interior. Starting late makes its measure-to-span ratio tend to one, also after converting back to natural densities since the derivative is nearly constant across the shrinking span.

The exact measure in the original density coordinate is L ∏_i ((α_i+β_i)/2). Every prefix cylinder in K has the same measure at its level, by translation of the tail. The normalized restriction of Lebesgue measure to K is therefore the fair independent Bernoulli digit measure. Integrating the absolute derivative P exp(−x) against it gives P L ∏_i(1+exp(−b_i))/2, which is the stated product.

**Null but Hausdorff dimension one.** Take a_i=2^(−i)/i. Now 2^i R_i∼1/i, so K is null. Put fair mass on binary digits. A level-i interval has mass 2^(−i+i₀−1), and these intervals are separated by at least c' 2^(−i)/i³. For an interval of small radius ρ choose i with ρ comparable to 2^(−i)/i³ and 2ρ no greater than the gap bound. It meets at most two such intervals, so its mass is O(2^(−i))=O_s(ρ^s) for every s<1. The mass distribution principle gives dimension one.

**Hausdorff dimension zero but packing dimension one.** Let N_(j+1)=N_j^4 with integer N_1≥2. Set a_i=2^(−i)(1+1/i)·2^(−N_j²) for N_j≤i<N_(j+1). The additional factor is nonincreasing, so prime realization and separation still apply. Just before N_j, the remaining span is O(2^(−N_j−N_j²)). A cover by at most 2^N_j intervals of this length has vanishing s-content for every s>0, hence Hausdorff dimension zero. But at i=N_j³ the minimum separation of level-i intervals is at least c' 2^(−i−N_j²)/i². Taking one point from each gives upper box dimension at least lim_j (i−O(1))/(i+N_j²+O(log i))=1. The same lower bound holds inside every fixed cylinder, since fixing finitely many digits changes the point count by a constant factor. To pass to packing dimension use the countably stabilized upper box definition: if a countable cover had supremum of upper box dimensions <1, close its pieces relative to K (closure preserves upper box dimension). By Baire, one closed piece would contain a nonempty relative open set, hence a cylinder, a contradiction. The packing dimension is one.

The map x↦P exp(−x) on the compact span is bi-Lipschitz, so all three geometric conclusions hold for the attained natural densities.

## Dictionary and scope

The [divisor cover](gauss_erdos25_divisor_gcd_branching_saturation_20261211.md) concerns saturation. Here the very same small overlap graphs have different *intermediate* spectra. The combinatorial branching is always binary; the log weights decide the geometry. Compare the [radix-width obstruction for Erdős 41](erdos41_radix_width_and_digit_products_20261210.md), where counting prefixes is not enough without the covering scale, and the [weighted tangents for Erdős 50](erdos50_weighted_tangents_20261207/README.md), where the tail and cylinder separation can likewise have different scales. At the near-dyadic boundary the useful sidecars are the sibling gap b_i−R_i and the total occupied length 2^i R_i. A geometric decay exponent alone cannot distinguish the fat and null examples.
