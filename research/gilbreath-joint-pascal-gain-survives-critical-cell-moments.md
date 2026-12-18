# The joint Pascal gain survives even a critical number of cell moments

**PROVED for equally spaced synthetic samples with derivative energy.** On a unit-gap cell of K gaps, pin the endpoints and the first r continuous cell moments of the perturbation (mean first), and read *all* leading absolute-difference depths 1 through K. Let J(K,r) be the sharp universal squared gain into the Euclidean norm on those depths. If r≤K+o(K/log K), then
```text
J(K,r) / binomial(2K−2,K−1) → 4/3.
```
In particular the joint gain retains the unpinned 4/3 limit even with K exact moments. This links the [joint-depth Pascal Gram](https://github.com/eliottcassidy2000/math/blob/e14d61558c0aa8b7eb455d7e58fc1a709c13d00c/research/gilbreath-joint-depth-gain-pascal-gram-four-thirds.md), the [sharp onset of moment sensitivity](https://github.com/eliottcassidy2000/math/blob/ed85cadfdf6d63f5e4524b881a77a91bb88fb9ac/research/gilbreath-pascal-sharp-cell-moment-cutoff.md), and the [one-depth change of optimizer](https://github.com/eliottcassidy2000/math/blob/723cc54afccda02d5231ce44235d683680528e84/research/gilbreath-first-moment-cutoff-alternating-winner-breaks-at-fourteen.md). It does not assert that the maximizing finite stencil remains alternating or that actual prime gaps obey the energy model.

## A block of signed rows jointly survives

For leading depth k on the exponential reference word, let B_k(x)=(-1)^j binomial(k−1,j) on [j,j+1), 0≤j<k, and zero elsewhere on [0,K]; a row sign is irrelevant. All these rows are realized on the same affine chart. Integration by parts in the moment constraints forces the perturbation derivative perpendicular to the polynomials of degree at most r. Thus the squared gain is at least the top eigenvalue of the Gram of projected rows (I−Π_r)B_k on any chosen block. Scaling the reference word realizes that linear gain for the nonlinear array. The unpinned full Gram is an upper bound and has the 4/3 limit.

Fix a nonnegative integer a, set k=K−a and n=k−1, and examine a shifted Legendre polynomial P_l(2x/K−1). The pairing with B_k is zero for l<n by finite differences. For l≥n write w=max(1,r−n); when r≥n this satisfies w=o(K/log K) or is bounded. For any q≥n,
```text
|Σ_(j=0)^n (−1)^j binomial(n,j) ∫_0^1 (j+t)^q dt|
 ≤ q!/(q−n)! · k^(q−n).
```
Indeed the sum is the integral of the nth forward difference of the monomial, and that difference is the average of its nth derivative on n unit increments. The coefficient of (x/K)^q in P_l(2x/K−1) has magnitude binomial(l,q)binomial(l+q,q). For n≤q≤l≤r, the first factor is at most K^(O(w+1)), the second at most 4^l. After division by K^q, the monomial pairing is at most q!/K^n, since k≤K. Stirling, with q=K+O(w+a+1), bounds this by exp(−K+O((w+a+1)log K)). Summing the surviving terms gives
```text
|<B_k,P_l>| ≤ exp((log 4−1)K + o(K)).
```
The Legendre squared norm on [0,K] is K/(2l+1), so the entire projection has squared norm at most exp((log 16−2)K+o(K)), even after summing all degrees up to r. The last unpinned row has squared norm binomial(2K−2,K−1)=exp(K log 4+o(K)); the relative projection cost is at most exp((log 4−2)K+o(K)), which vanishes.

For any fixed last s rows, Cauchy–Schwarz now shows that projection changes no Gram entry by a nonvanishing fraction of the last-row squared norm. The normalized limiting entries at offsets a,b are 2^(−a−b), using Vandermonde and consecutive binomial ratios. Its top eigenvalue is Σ_(a=0)^(s−1)4^(−a). Letting s grow after taking the limit in K gives the lower bound 4/3, matching the original upper bound. Unlike the one-row optimizer, this conclusion needs only a whole block of attainable test rows with negligible relative loss, not an exact signed partition at each depth.
