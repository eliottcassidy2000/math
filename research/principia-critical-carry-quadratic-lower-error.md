# The critical carry lower error is quadratic, without the log

Write τ=log(17)/log(81/64). The lower side of the [sharp asymptotic](https://github.com/eliottcassidy2000/math/blob/61e091afffd359a9994aa83535e74690be89e4fd/research/principia-critical-carry-sharp-cubic-leading-constant.md) satisfies
```text
L_min(r) >= (4τ/π²) r³ − O(r²).
```
In [Euler's quantitative lower proof](https://github.com/eliottcassidy2000/math/blob/0aa08e04bd2578861ab7dfefe1e6636229e11b81/research/principia-critical-carry-quantitative-lower-error.md) the logarithm came from making every prefix digit individually close to its cap. The actual sign test only needs a bounded *total* deficit.

Use the established reverse-carry notation a=64/81, b=17^r, D=17b+65, d_j=b−y_j. Since d_j≥−3 and d_j≤(65/17)(a^(−j)−1), the digits satisfy
```text
0 ≤ D−e_j ≤ 257+(5265/17)(a^(−j)−1).
```
Let J=floor(τr), with no logarithmic retreat. Summing the geometric progression and using a^(−J)≤b gives
```text
sum_(0≤j<J) (D−e_j)/D
  ≤ 257J/D + (5265/17)·b/[D(a^(−1)−1)]
  ≤ 257J/D + 336960/4913 = O(1).
```
The same estimate holds on a shorter prefix because the summands are nonnegative. This is a shared defect bound, not a pointwise sign claim near the edge.

Put n=r+1, N=L−1, x₁=(1−cos(π/n))/2. Use the [first-root test Q](https://github.com/eliottcassidy2000/math/blob/8ff136a04ef46f89f6c32c6a73783c0a72fa82e6/research/principia-critical-carry-chebyshev-sign-constant.md). Its sup norm and variation are uniformly bounded, its signed prefix at x₁ is exactly half its absolute integral, and it is positive and bounded below by an absolute constant on x₁≤x≤x₁+h/n² for a sufficiently small fixed h>0. Indeed its cancelled scaled ratio tends to 1/2 at the removable first root. We may assume c r³≤L≤(4τ/π²)r³, since the earlier lower bound supplies the left side and the right is the only case of interest.

For a fixed large K, set x=x₁+K/N. For large r this lies in that positive strip. Relative to the half-mass cut its extra discrete mass is at least c₀K−O(1), the O(1) coming from the bounded grid variation; the total absolute discrete mass has the same O(1) quadrature error. If Nx≤J−1, then the signed test scores at least its full-cap prefix contribution minus O(D), by the shared deficit and bounded sup. Outside this prefix the adversary can charge at most D times the absolute remaining mass. Taking K large enough makes the sum strictly positive, contrary to the Hasse marks. Consequently N x₁+K>J−1. Using J=τr+O(1) and x₁=π²/[4(r+1)²]+O(r^(−4)) yields the bound above.

No upper-side quadratic error or pinned-phase statement follows.
