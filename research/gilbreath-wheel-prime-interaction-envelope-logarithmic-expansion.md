# All log orders of the sharp prime-wheel envelope

Start with [Weil's sharp leading k/log k envelope and its free-packet attainment](https://github.com/eliottcassidy2000/math/blob/0171e4e861fa196d05e4e360a376e4f705afd00d/research/weil-gilbreath-rank-k-wheel-sharp-prime-interaction-envelope.md). For a fixed λ≥0 let m=λk+O(1), L=log k, and define
```
S_(k,m)=Σ_(p>m+k) [−log(1−k/(p−m)) + k log(1−1/(p−m))],
f(t)=log(t/(t−1))−1/t,
μ_j(λ)=∫_(1)^∞ f(t) log^j(t+λ) dt.
```
For every fixed N≥0,
```
S_(k,m) = k Σ_(j=0)^N (−1)^j μ_j(λ)/L^(j+1) + O_(λ,N)(k/L^(N+2)).
```
In the synchronized bridge regime m=k+12, the first correction is explicit:
```
μ_0(1)=1,
μ_1(1)=π²/6−1+log²2,
S_(k,k+12)=k/L − (π²/6−1+log²2)k/L² + O(k/L³).
```
This is an expansion of the envelope and of the freely placed packet attaining it, not an assertion that the rigid five-gap bridge realizes the envelope.

## Uniform replacement by the logarithmic integral

Choose B>N+4 and retain 1+L^(−B)≤(p−m)/k≤L^B. In the deleted low region, count all integers: there are O(k/L^B+1) and each costs at most O(L), since p−m−k≥1 for integral m,k. In the deleted tail, O(k²/(p−m)²) summed over all integers is O(k/L^B). Both are negligible for the target expansion. On the retained region the difference between the exact summand and f((p−m)/k) is uniformly O(k/(p−m)²); its all-integer sum is O(1).

Use the effective prime number theorem with an error O(x exp(−c√log x)), for example by partial summation from the [effective de la Vallée Poussin-style Chebyshev bound](https://arxiv.org/abs/2211.00840). Partial summation is harmless since f is decreasing, with total variation O(log L) on the retained interval. The endpoint size is O(kL^B) and the PNT error is smaller than k/L^A for every fixed A. Thus the retained sum equals the integral against dx/log x up to the claimed error. Substitute x=m+kt, giving k dt/(L+log(t+m/k)); replacing m/k by λ costs at most O(L^(-2)) in the resulting full integral. Restoring the integral's deleted ends costs O(k log L/L^(B+1)), or less. The finite geometric identity for 1/(L+y), y=log(t+λ)≥0, leaves a remainder bounded by y^(N+1)/L^(N+2). All logarithmic moments of f are finite. This proves the expansion.

## First logarithmic moment at λ=1

Substitute u=1/t and split log(1+u)−log u. The negative log u term gives
```
Σ_(j≥2) 1/[j(j−1)²] = ζ(2)−1
```
by expanding −log(1−u)−u. For the log(1+u) term, integrate by parts using that the negative derivative of G(u)=(1−1/u)log(1−u) is [−log(1−u)−u]/u². The boundary terms vanish. The resulting integral is
```
∫_0^1 G(u)/(1+u) du
 = ∫_0^1 [2/(1+u)−1/u] log(1−u) du
 = ζ(2)−2Li_2(1/2) = log²2.
```
The last identity also follows by differentiating Li_2(x)+Li_2(1−x)+log x log(1−x), then taking x→0 and x=1/2.
