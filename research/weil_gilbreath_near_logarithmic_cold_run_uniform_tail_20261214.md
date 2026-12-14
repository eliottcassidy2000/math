# A near-logarithmic cold run is rare on actual consecutive primes

Put L=log X and k=floor(L/(10,000 log L)). The number of actual prime launches P in [X,2X] with at least k−2 consecutive full-gap changes of magnitude exactly 2 is
```
O(X exp(−k/4)).
```
This uses **no gap cap** and not even the finite-wheel improvement over two choices per sign. The bound is for an exceptional set of launches, not a maximum run length. At every fixed 0<θ<1 there is also a stronger rate at the corresponding shorter scale: with k=floor(L^θ), the number of such starts is at most
```
X exp(−((1−θ)/2−o(1)) k log L).
```

The [earlier growing-length wheel proof](https://github.com/eliottcassidy2000/abstract-structures/blob/ac3f3d2cd064af17f8b759418440bfd66c2abbdf/abstract-concepts/gilbreath-uniform-cold-run-stretched-exponential-prime-tail.md) used one full CRT wheel through primes of order log X. Here we keep only a bounded number of primes in each inclusion–exclusion term. That allows the individual primes to reach much higher while leaving a small total counting error. As in that proof, keep the marked first gap and the whole increment word before using the sieve.

## A short even Bonferroni truncation

Fix a distinct offset tuple h_0,…,h_(k−1), and let ν_p be its number of residues mod p. For primes z<p≤y and even r≥2 define μ=∑ν_p/p. The number of x∈[X,2X] avoiding all of the corresponding forbidden residue sets is at most
```
X [ ∏(1−ν_p/p) + (e μ/(r+1))^(r+1) ]
 + O((r+1)(ky)^r).
```
Indeed, upper Bonferroni counts only squarefree products of at most r distinct primes. Each such product has exactly ∏ν_p forbidden intersection classes by CRT, and replacing their counts in the interval by the continuous main term costs at most O(∏ν_p)≤O(k^r). The number of terms is at most (r+1)y^r. The truncated sum of main fractions is at most the full product plus its next elementary symmetric function: apply the two Bonferroni inequalities to *independent* auxiliary Bernoulli events having probabilities ν_p/p. That next function is bounded by μ^(r+1)/(r+1)!. No independence assumption about the actual primality events is used.

Set D=∏_(a<b)|h_a−h_b|. As in the previous proof, a collapsed residue class loses no more classes than its number of collided pairs, hence
```
sum_(z<p≤y) (k−ν_p)/p ≤ log D/(z log z).
```
Thus the product is at most exp(−k∑_(z<p≤y)1/p + log D/(z log z)). This is the step where the growing tuple is kept uniform.

## Near-logarithmic length

Split first gaps at G=exp(k/4); larger ones contribute at most X/G+1 because consecutive-prime first-gap intervals are disjoint except for at most one crossing the right endpoint. For every remaining launch the first gap and the signs determine h_i=ig+c_i with |c_i|=O(k²). There are O(G·2^k) tuples; all relevant ones are strictly increasing. Their discriminant log D is O(k³), uniformly.

Take z=L², y=L^8, r=40k (always even). The sieving primes are below X for large X. Mertens' prime reciprocal sum gives ∑1/p=log 4+o(1), so μ≤2k. The collision loss is O(k³/(L² log L))=o(k); the Bonferroni tail is exp(−Ω(40k)) with exponent larger than 2k. The interval-count error is at most X^0.05 for sufficiently large X: log(k y)≤9 log L and r≤40L/(10,000 log L). Multiplying through by G·2^k leaves the short-gap part at most X exp(−(log 2−1/4−o(1))k)+X^(0.05+o(1)). Since log 2−1/4>1/4, the large-gap part sets the displayed bound.

## Sharper rate for a fixed power of log X

Now take k=floor(L^θ), G=exp(((1−θ)/2)k log L), z=L³, r the least even integer at least 40k log L, and y=exp(L/(10r)). We have y>z and y<X eventually. Mertens gives
```
sum_(z<p≤y)1/p = (1−θ)log L−O(log log L).
```
In particular μ≤2k log L. The discriminant log D=O(k³ log L) gives loss o(k), and log((r+1)(ky)^r)≤L/10+o(L), because r log k=O(k(log L)²)=o(L). The Bonferroni tail is exponentially smaller than the local product upper scale, and the number of short-gap tuples is exp(((1−θ)/2+o(1))k log L). The product bound, tuple union and the same large-gap split give the stated exponent.

This combines three separate ideas: [the cold-run CRT collision charge](https://github.com/eliottcassidy2000/abstract-structures/blob/ac3f3d2cd064af17f8b759418440bfd66c2abbdf/abstract-concepts/gilbreath-uniform-cold-run-stretched-exponential-prime-tail.md) keeps multiplicities uniform; [Lichtman–Teräväinen's fixed-dimensional upper sieve](https://arxiv.org/abs/2111.08912) motivates replacing the full wheel by a truncated divisor sum without relying on any k-dependent implicit constant from that bound; the [marked cold-word weight calculation](https://github.com/eliottcassidy2000/math/blob/038db7bb4ec1e63fc83f69ddb8535a63ae6740c7/research/weil_gilbreath_exact_cold_word_averaged_singular_series_20261214.md) is a distinct normalization retaining the initial phase. None of these estimates bounds residue-only runs in arbitrary iterated-difference rows: the exact ±2 gap change is what gives a one-gap, one-word description.
