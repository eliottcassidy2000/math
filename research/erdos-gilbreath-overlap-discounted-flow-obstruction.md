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

## Exact first-order constant in the convex hull for palindromic starts

In the [discounted convex hull of walks](https://github.com/eliottcassidy2000/abstract-structures/blob/e22fbe557cb5bcb17f7fd7e2da83a1f6c50e0acd/abstract-concepts/gilbreath-overlap-discounted-flow-and-balance-gap.md), the distance lower bound is first-order sharp whenever the marked source s equals its reversal. This includes the all-zero ten-read example, so 19/32 is the actual first-order coefficient in that hull, and the earlier 15/32 bound cannot be attained there for r close enough to one.

Indeed route one unit from s split equally among all destinations along undirected shortest paths. Encode backward traversal as negative signed edge mass. The resulting x has incidence (S−D)x=δ_s−U_d and ℓ¹ norm at most A_s. Reversal of words reverses the direction of each overlap edge, fixes s and preserves U_d. If R is its edge permutation, replace x by (x−Rx)/2. This preserves incidence, forces total edge mass zero, and does not increase the ℓ¹ norm. The distance dual gives the reverse inequality, so the signed optimum is A_s.

On the zero-sum edge subspace, S−D is onto the zero-sum vertex subspace: ordinary signed incidence is onto by connectedness, and the total edge sum can be corrected with an all-zero self-loop. Fix a right inverse on a complementary subspace. For r close to one, S−rD restricted to the same complement remains invertible onto the zero-sum vertex space. Correct x there by O(1−r) to an x_r with (S−rD)x_r=δ_s−U_d, while still Σ x_r=0. Now U+(1−r)x_r is strictly positive for r close enough to one, has total one, and satisfies the marked discounted-flow constraint. Its TV from U is (1−r)A_s/2+O((1−r)²), matching the lower bound. This is a convex-hull attainment, not a claim for one tape.

## A finite-r lower bound retaining every distance layer

[The remote-state bound](nemenyi-gilbreath-long-overlap-remote-state-balance-cost.md) retains just the first two layers. Keep them all by putting a_j=1+r+⋯+r^(j−1) for j≥1 and a₀=0. Test the marked equation with the potential −a_(d_s(v)). If an edge moves a step toward the entrance its test value is −1 (because a_(j+1)=1+r a_j). If it moves away the value is r−(1−r²)a_j, between −1 and r. If it stays in the same layer it gives −(1−r)a_j, also in that interval. Therefore the exact all-layer bound is
```
TV(ν,U) ≥ (1−r)/(1+r) · 2^(−d) Σ_v a_(d_s(v))
        = [1−2^(−d) Σ_v r^(d_s(v))]/(1+r).
```
The distance-one terms reproduce the shared-word marginal bound; the distance-two terms reproduce the remote-state improvement; each farther layer brings another positive contribution. At width eight, stride two, and an all-zero entrance the first four layer sizes are 1,6,21,36 ([Euclid's count](https://github.com/eliottcassidy2000/abstract-structures/blob/03e1b30d0f09a5069996044740700580f69c17ad/abstract-concepts/gilbreath-discounted-transport-distance.md)). This yields [64−1−6r−21r²−36r³]/[64(1+r)] for every r, with first-order coefficient 39/32. No claim of finite-r equality is made for this bound.
