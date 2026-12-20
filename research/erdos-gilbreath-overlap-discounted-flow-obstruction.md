# A discounted-flow obstruction to balance when stride windows overlap

The [free four-state calculation](weil-gilbreath-stride-three-geometric-tetrahedral-range.md) can attain exact uniform balance once the geometric ratio is large enough. In contrast, as soon as stride windows overlap, **no** ratio 0<r<1 gives exact uniform weighted balance, even on an unrestricted sign tape. This follows from the marked entrance, not from a first-weight capacity estimate.

Use [the filtered-tape representation](https://github.com/eliottcassidy2000/abstract-structures/blob/114342f2d1cb2f79ca8365424427b6a441f3f1b5/abstract-concepts/shannon-gilbreath-stride-weighted-sharpness.md). With k reads and stride m, write ℓ=k−m for the visible sign window. Assume ℓ>m and put d=ℓ−m. Label a window by its full ℓ-bit word; its source and destination are respectively its first and last d bits. At successive stride starts the destination of one window equals the next source, including when d>m.

Let ν=(1−r)Σ_{j≥0}r^j δ_{W_j} be the exact weighted frequency law, with s₀ the initial source word. Write Sν,Dν for its source and destination marginals. Even for arbitrary taps on the original odd-residue tape there is an exact law:
```
Sν − r Dν = (1−r) δ_{s₀}.
```
In contrast, the uniform distribution U on ℓ-bit words has both marginals uniform on d bits. Testing the exact law against s₀ and bounding the range of 1[source=s₀]−r 1[destination=s₀] by 1+r gives
```
TV(ν,U) ≥ (1−r)(1−2^(−d))/(1+r).
```
The test may use a different s₀ on each rank phase; the numerical bound is independent of that choice. In particular it holds for consecutive primes too, without any prime correlation assumption. The usual first-atom bound still gives TV≥1−r−2^(−ℓ) whenever positive, so the larger of the two bounds may be kept. Already at the first overlap d=1, the marked entrance leaves a positive gap (1−r)/(2(1+r)) even where the first-atom bound is zero. For stride m=3 this begins at seven reads, not the five-read tetrahedron.

At r→1 the optimal distance at least goes to zero at the linear rate: the all-words overlap graph is balanced and strongly connected (append m freely chosen bits per step; after enough steps any state can be reached), so an Euler tour visits each ℓ-bit edge once per period L=2^ℓ. Comparing its geometric phase weights (1−r)r^j/(1−r^L) with 1/L gives TV≤(1−r)L/2+O_L((1−r)²) on unrestricted tapes. More precisely their first-order differences are (1−r)((L−1)/2−j)/L, so the upper first-order coefficient is L/8 for even L. Thus the optimum is Θ_ℓ(1−r), but this does not determine its exact coefficient or assert that the Euler-tour tape is realized on prime ranks.

## Deeper overlap gives a stronger distance bound

Ignore edge directions on the overlap graph and let d_s(v) be the shortest number of shifts from the marked source s=s₀ to v. Write D_s=max_v d_s(v) and A_s=2^(−d)Σ_v d_s(v). Test the same exact law with d_s instead of the indicator. The marked value at s is zero, but the uniform target gives (1−r)A_s. On each edge the test function is d_s(source)−r d_s(destination). Consecutive distances differ by at most one, so this function is in [−1,1+(1−r)D_s]. Consequently
```
TV(ν,U) ≥ (1−r) A_s / [2+(1−r)D_s].
```
The first-order coefficient is at least A_s/2. For stride three and four overlap bits (ten reads), the all-zero marked state has 11 other states one step away: these are exactly those with a zero first bit or zero last bit, excluding itself. The remaining four are two steps away, so A_s=19/16 and the coefficient is at least 19/32, versus 15/32 from the single-state indicator. The refinement works for every marked word, not just the all-zero instance.

For general d, the maximum undirected degree is at most 2^(m+1). A ball of radius t has at most 1+2^(m+1)+⋯+2^((m+1)t) states. Comparing with 2^d shows A_s ≥ d/(m+1)−O(1) uniformly in s and m (sum the exponentially decreasing ball proportions up to floor(d/(m+1))). Thus at small 1−r the obstruction can grow linearly in the overlap length for fixed stride. This is a lower bound, not a claim that a single deterministic discounted path attains the corresponding transport cost.
