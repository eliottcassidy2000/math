# Exact testing exponents for the two alternating-wheel laws

For a band of 2m entries write U for uniform admissible gap, J for the gap of a uniformly sampled admissible (gap,start), X=log(J/U), and a_m=m/log m. Let ψ(t)=t log 2−log(1+t). [Euler's exact wheel moment limit](https://github.com/eliottcassidy2000/math/blob/2a82d5fc4150522263a70477d4266c496455f84b/research/gilbreath-wheel-gap-sampling-exponential-separation.md) states a_m^(-1) log E_U exp(tX)→ψ(t) for each fixed t>0.

**Full threshold tradeoff.** For every fixed z in (log 2−1, log 2−1/2), put β=log 2−z and I(z)=β−1−log β. Then
  U(X≥za_m)=exp(−(I(z)+o(1))a_m),
  J(X≤za_m)=exp(−(I(z)−z+o(1))a_m).
Strict versus weak threshold makes no difference to the exponent. In particular the exact overlap is
  1−TV(U,J)=exp(−(log 2−1−log log 2+o(1))m/log m).
The constant is 0.0596601…, versus 0.0588915… from the Hellinger upper bound. The best equal-prior testing error is half the overlap and has the same exponent.

## Proof

Choose t=1/β−1∈(0,1), so ψ′(t)=z. Chernoff under U on the upper tail gives the bound with exponent tz−ψ(t)=I(z). Since E_J exp((t−1)X)=E_U exp(tX), the lower tail under J gives exponent (t−1)z−ψ(t)=I(z)−z.

For matching lower bounds, use the probability law Q_t with density exp(tX)/E_U exp(tX) against U. For each sufficiently small fixed δ>0, its scaled log moment at δ converges to ψ(t+δ)−ψ(t); at −δ it converges to ψ(t−δ)−ψ(t), using δ<t. These equal ±δψ′(t)+O(δ²). Markov's inequality therefore shows that for every fixed ε>0 the event |X/a_m−ψ′(t)|≤ε has Q_t probability tending to 1. For the U lower bound choose t′ with ψ′(t′) just greater than z and use a narrow interval contained strictly above z. Undo the tilt by multiplying by E_U exp(t′X) · exp(−t′X). Bring the interval and t′ back to z and t after taking the limit. For J choose ψ′(t′) just below z and undo the tilt using E_U exp(t′X) · exp((1−t′)X). This proves both exponents and handles atoms at the decision threshold. Finally the overlap is U(X≥0)+J(X<0), so taking z=0 gives the claimed rate.

The proof retains a named shared gap before pooling starts, like the [Sudoku tiling readout](https://github.com/eliottcassidy2000/math/blob/887772c5c2bf4aa0fbec0690facd1b22cc746c71/research/sudoku-tiling-reports-six-ten-twelve-sharp-stack-budgets.md); the tilt matches a target slope rather than moving every coordinate equally, as in the [toothpick slope carrier](https://github.com/eliottcassidy2000/math/blob/cbb51e9e815d6635bcf4713171753caaec0b5353/01-canon/theorems/THM-2507-truncated-radon-toothpick-tomography-and-nonaffine-root-boundary.md). Like the [affine first-hit split compactification](https://github.com/eliottcassidy2000/math/blob/main/research/collatz-split-compactification-survivor-boundary.md), it keeps the direction of strict threshold passage rather than inferring it from an undirected near-match. These are exact exponential rates for wheel phases, not for actual prime runs.
