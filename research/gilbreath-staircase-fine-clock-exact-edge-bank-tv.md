# The longest one-sheet banks have exact fine-clock TV rates

[Euler's trace bound](https://github.com/eliottcassidy2000/math/blob/b466a6a6a89acd433d4b938684debf55a63ad1ad/research/euler-staircase-full-clock-linear-trace-tv.md) is sharp for the mass added to the q longest active lengths, but not for their total variation. Fix distinct finite λ_1,λ_2 at log-odds λ_j/m, and q→∞, q=o(m). Then on the q longest lengths of a **single** parity the exact TV asymptotics are
```
active:   |λ_2−λ_1|/(π sqrt(2π)) · sqrt(log q/m),
inactive: |λ_2³−λ_1³|/(6π sqrt(π)) · q/m^(3/2).
```
Here active means parity equal to the side m. These are not bounds on a bank mixing the two sheets.

## The actual long-edge biases

For i=m−2s with 0≤s<q, the [active oscillator estimate](https://github.com/eliottcassidy2000/math/blob/b466a6a6a89acd433d4b938684debf55a63ad1ad/research/euler-staircase-full-clock-linear-trace-tv.md) gives `w_i(t)=w_i(0)(1+O(q/m))` for |t|≤Λ/m. The signed marginal displacement at clock λ/m is thus `d_i(λ)=(λ/(2m)) w_i(0)²(1+O(q/m))`. Since `w_i(0)²=(m−2s)c_(m−s)c_s`, the sum of its fourth powers is `(1+o(1))m log q/π²).

For inactive i=m−1−2s with 0≤s<q, integrate the same oscillator equation twice, using w_i(0)=0 and w_i'(0)=−u_i. On the indicated clock interval Ω_i²=O(m(q+1)); the integral equation gives `w_i(t)=−u_i t(1+O(q/m))` uniformly, including the relative estimate for nonzero t arbitrarily near zero (bound sup |w_i(v)/v| on each smaller interval). Hence `d_i(λ)=u_i² λ³/(6m³)(1+O(q/m))`. The [inactive formula](https://github.com/eliottcassidy2000/math/blob/f7729f1c2a7eeb440a46ddccdc441b4d066e38f5/research/gilbreath-cauchy-inactive-cubic-profile-and-information-growth.md) yields `sum_(s<q) u_(m−1−2s)^4 ∼ m³ q²/(2π²)`: for growing s=o(m), u_i²∼m^(3/2)√s/π by Stirling, while the bounded initial s contribute only O(m³). The concrete leading regression distinguishes the sheets even though both are blind at the full-clock scale.

## TV measures quadrature, not the trace

On a single sheet the fair kernel is I/2, and for a fixed-sign bias its perturbation is semidefinite. The [determinantal product comparison](https://github.com/eliottcassidy2000/math/blob/4e62659ce672f299751a716533da793e13233cac/research/euler-staircase-critical-parity-tv-gaussian-profile.md) bounds the error in replacing the joint law by the product with its actual marginals by O(sqrt(max|d_i|·B) exp(2B)), where B=sum d_i². On either bank this is o(√B), since max|d_i|→0. For the product, relative to the fair cube, the linear density difference between the two hypotheses is `2 sum (d_i(λ_2)−d_i(λ_1))Y_i`, Y_i=2X_i−1. By Walsh orthogonality the remainder of each density after its linear term is O(B) in L² (sum the squares of all products of size at least two). For distinct fixed λ, the two B scales are comparable to or smaller than the squared norm of their difference. Thus TV is asymptotic to the fair expectation of the absolute value of that signed weighted sum without the factor 2.

On the active bank its largest weight divided by the Euclidean norm is O(1/sqrt(log q)); on the inactive bank it is O(1/sqrt(q)). The triangular-array CLT and bounded second moments therefore turn the absolute first moment into √(2/π) times the Euclidean norm. Substituting the two profile sums proves the constants. In particular the active one-sheet TV is smaller than the monotone-coupling trace scale by a factor of order sqrt(log q/q). This distinction is precisely between total transported mass and a [named statistical read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The result describes the binomial-time geodesic experiment, not prime adjacency.
