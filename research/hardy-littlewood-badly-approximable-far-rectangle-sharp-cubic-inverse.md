# Badly approximable far rectangles have a sharp cubic inverse for general counts

The [irrational far-edge classification](https://github.com/eliottcassidy2000/math/blob/8fbc9a8c5c4e3f86720d0d176e3f8cb0e5b49e2c/research/hardy-littlewood-far-edge-rectangle-exact-delay-ratio-classification.md) proves qualitative recovery via two nearly coincident signed paths. The [detuned sinusoid obstruction](https://github.com/eliottcassidy2000/math/blob/ef91ef8d41cc1018912b7a46fb66178bff453303/research/hardy-littlewood-far-edge-detuned-cubic-near-alias.md) shows that an exponent larger than 1/3 is impossible. For badly approximable delay ratios, **1/3 is sharp for all monotone count models**, with no smoothness or single-frequency restriction.

Fix 0<α<β<1, τ=−log β, σ=−log α, and suppose θ=σ/τ is badly approximable: ||qθ||≥c/q for all positive integers q. Use the normalized cumulative count a(t)=A(e^t)t²/(s₂e^t), where A is nonnegative and nondecreasing, a is eventually bounded above, and s₂=2C₂. Define the relative rectangle error r(t) by
```
a(t−σ)[a(t)−β a(t−τ)]/(1−β)=1+r(t).
```
The conventional relative error in the original rectangle differs from r(t) by a term tending to zero. For small ε=limsup|r(t)|,
```
limsup |a(t)−1| ≪ ε^(1/3).
```
Constants depend only on the fixed delays, their approximation constant, and the count bound. This still assumes a bound on the four-prime rectangle error, which is not proved here.

## Why following single paths is too expensive

Put u=log a. For ε small, the rectangle equation and the upper bound give an eventual positive lower bound on a. The equation gives
```
u(t) = w(t)u(t−τ) − (1−w(t))u(t−σ) + e(t)
```
where |e|≪|r|, by dropping log(1+r) from a log-sum-exp and using its Lipschitz bound. By integrating its derivative along the segment from zero to the two inputs, |w−β|≪sup |u| on the relevant tail. Monotonicity also gives u(t+h)−u(t)≥−h for h≥0 and t large. In particular a positive extreme cannot be followed by a negative one across a gap much smaller than their amplitude.

Let M=limsup |u|. The case ε=0 follows from the qualitative classification. For positive small ε we may assume M is small by the quantitative fixed-path argument in that classification: first pick a fixed signed near return within any prescribed tolerance, then send ε to zero. It suffices to treat 0<M and ε≤M³, as otherwise the bound is immediate. Choose t_j tending to infinity with s u(t_j)→M, s∈{−1,+1} fixed. In every fixed-length lookback window of these t_j, the eventual upper bound on |u| tends to M.

Expand the equation for N steps as a random walk: at time v move back by τ with probability w(v), and by σ otherwise. If k is the number of σ steps, the contribution at depth N is (−1)^k u(t_j−(N−k)τ−kσ). The additive residual from the expansion is O(N ε+o_j(1)). Hence the expected deficit from M of the signed depth-N endpoint value (times s) is O(N ε+o_j(1)). Since the deficits are bounded below by −o_j(1), the probability of a signed endpoint below 3M/4 is O(Nε/M)+o_j(1). The same bound holds at any nearby depth N′.

## A pair of opposite paths of positive total probability

For any Q sufficiently large there exist positive integers a,b with b odd, a+b=O(Q), and
```
0 < aτ−bσ < C/Q.
```
Indeed apply Dirichlet approximation to 2θ with denominator at most Q. Bad approximation forces the reduced denominator q to be ≫Q, so the first q fractional parts of 2kθ are each within O(1/Q) of an appropriately permuted q-point mesh. They hit a length-O(1/Q) interval immediately on the desired side of −θ modulo one (the interval can be chosen a fixed O(1/Q) away from its endpoint to ensure strictness). Set b=2k+1 and take the corresponding integer a. The bound for 2θ follows from the assumed bound for θ at denominator 2q. Choosing Q comparable to a sufficiently large constant times 1/M gives Δ=aτ−bσ in (0,M/2).

Use N=ceil(M^−2) and N′=N+a−b. Compare endpoints at depth N with k σ steps and depth N′ with k−b σ steps. The second delay is the first plus Δ, and its sign flips because b is odd. Choose the parity of k so the second (earlier in time) endpoint is required to be positive for the good event, and the later one negative. Monotonicity prohibits both good events for any such k, because a drop from ≥3M/4 to ≤−3M/4 would exceed Δ.

For comparison, let Q_N and Q_N′ be the path measures with **constant** τ probability β. The σ counts have binomial laws. In the interval of k of the chosen parity with |k−(1−β)N|≤sqrt(N), there are ≫sqrt(N) integers. For all those k, the two binomial probabilities at k and at k−b are each ≫1/sqrt(N) by Stirling's formula: the second is also within a fixed multiple of sqrt(N′) of its mean since a,b=O(1/M). At least one of the two chosen endpoints is bad for every such k. Consequently the sum of the two *baseline* bad probabilities is bounded below by a positive constant.

The true walk probabilities may depend on the visited points, but each conditional transition differs from its baseline value by O(M)+o_j(1). For any path event V, Cauchy–Schwarz gives
```
Q_N(V)² ≤ P_N(V) E_(P_N)[(dQ_N/dP_N)²].
```
The conditional second moment of each one-step likelihood ratio is 1+O(M²)+o_j(1), since both baseline probabilities are fixed strictly between 0 and 1. Iteration bounds the displayed second moment by exp(O(NM²))+o_j(1), uniformly bounded at both depths. Hence at least one actual bad probability is bounded below. Comparing with the deficit estimate gives Nε/M≫1, and so ε≳M³. This argument does not require a uniform posterior or independent steps under the true walk.

The converse sharpness is the cited detuned cosine construction: for badly approximable θ, there are arbitrarily fine odd-half returns of order 1/q, and adjusting the frequency cancels the first-order phase error. It gives size Θ(1/q) in u with rectangle error O(1/q³) in valid monotone integer-count models. The proof above supplies the previously missing bound for arbitrary monotone counts. The decisive change from the pure-path proof is to compare binomial-size families of histories, paying constant probability rather than the exponentially small probability of one named path.
