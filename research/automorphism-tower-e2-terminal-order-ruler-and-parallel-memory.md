# Exact terminal size remembers the entire parallel timer vector; delay is its ruler envelope

Shannon's [ternary terminal cubic order law](https://github.com/eliottcassidy2000/math/blob/47d4829ab845683e70ea7c9fb00f1de40e82a836/research/shannon-split-ternary-terminal-group-order-cubic-law.md) motivates the corresponding binary ordinary-Aut result. The [e=2 first completion formula](automorphism-tower-e2-exact-first-complete-rung-and-tall-lower-bound.md) and [parallel prime-isolated timer bank](automorphism-tower-parallel-prime-isolated-ordinary-timers.md) admit an exact terminal-order decoder and an explicit inversion of the stopping clock.

## 1. Single timer: the information increment is the ruler
For e=2, p≥5, the final group is J×(F^T⋊P), F=AGL₂(F_p), P the Sylow 2-product on the distinct binary place values of T. Therefore
```
|G_terminal(T)|=|J| |F|^T 2^(T−s₂(T)),
|F|=p³(p−1)²(p+1),
```
where s₂ is binary digit sum. The second formula is the order of AGL₂, and the exponent of 2 is the sum of 2^j−1 for the binary orbit sizes 2^j. Define the same terminal-bank expression also at T=0,1 for comparison. Then
```
|G_terminal(T)|/|G_terminal(T−1)|=|F|·2^v₂(T).
```
Indeed s₂(T)−s₂(T−1)=1−v₂(T). Thus the terminal-order increment reads exactly the binary merger valuation, not merely the net number of blocks.

The first complete rung τ(T) from the previous theorem obeys
```
τ(T)−3 = max_(1≤u≤T)(u+v₂(u)).
```
For a fixed j, the greatest u≤T divisible by 2^j is 2^j floor(T/2^j), and its possible delay value u+j is exactly T+j−(T mod 2^j). Maximizing over all j and u gives the formula. Equivalently the excess binary logarithm of each *terminal order increment* is the v₂ ruler that produces the running maximum clock. So the complete-rung function is monotone in T, but not strictly, whereas terminal order is strictly monotone. This is distinct from the split ternary branch where stopping time can even decrease.

## 2. Exact inverse and equal-time fibers
For a proposed complete rung n set t=n−3≥1. Precisely the initial heights T≤t with
```
T ≤ I(t):=min_(0≤j≤floor(log₂ t))
       [ 2^j(floor((t−j)/2^j)+1)−1 ]
```
have τ(T)≤n. This follows by solving 2^j floor(T/2^j)+j≤t for each j separately; j=0 enforces T≤t, so scales above log₂t cannot contribute. For actual e=2 seeds restrict T≥2. Thus the seeds with first complete rung exactly n form the interval [I(n−4)+1,I(n−3)] intersected with T≥2 (empty intervals are missing rungs). No search through intervening groups is needed.

More locally a strict record of u+v₂(u) at u=n₀ with k=v₂(n₀) has a complete-time plateau of exact length
```
L(k)=min{j≥1:j+v₂(j)>k}.
```
For 1≤j≤k, v₂(n₀+j)=v₂(j) since j<2^k (except the trivial k=0 case with the plateau immediately ending). The next value exceeding n₀+k is therefore given by this criterion, with j=k+1 automatically exceeding if all smaller j fail. This distinguishes a new record location from all delayed locations in its fiber. At n₀=2^k a strict record is guaranteed, so the plateau length L(k) occurs for every k and tends to infinity (j+v₂(j)≤j+log₂ j). The terminal order nevertheless distinguishes every seed on the plateau by its ruler increment.

## 3. Parallel memory: the order alone recovers every initial height
Fix distinct p_i in a common dyadic interval (P,2P), each ≥5, with the pairwise nonabelian simple disjointness used in the independent timer theorem. The final group of the parallel bank is the actual product of local terminal groups, not just a scalar product of their orders. Let C=∏|J_i|, a constant determined by the chosen primes and field charts. Then
```
|G_terminal|/C = ∏ [p_i³ (p_i−1)²(p_i+1)]^(T_i) · 2^(Σ(T_i−s₂(T_i))).
```
For i≠j there is no divisibility p_i|(p_j−1) or p_i|(p_j+1): both p_j±1 are even and smaller than 2p_i, so neither equals the odd prime p_i or a higher positive multiple. Consequently
```
T_i = (v_(p_i)(|G_terminal|) − v_(p_i)(C))/3.
```
This decodes the entire vector of independent initial clocks directly from the scalar order, even though the global first complete rung records only max_i τ(T_i). Composition factors give a second decoder: the multiplicity of PSL₂(F_(p_i)), after subtracting the fixed companions, equals T_i. Thus the old *summand vs multiplicand* distinction is exact here: the max stopping operation collapses a whole family of height vectors, whereas the multiplicative terminal order with isolated prime valuations recovers every coordinate.

## Transfer
Ferrers/Zeckendorf: the inverse stopping formula is an intersection of dyadic staircase bounds, while the record fibers are contiguous runs. Recamán: the terminal order retains every deposited block even when the first-hit clock has stabilized; the memory is not the stopping time. Tournament relational information: dividing out the common local affine size exposes the hidden binary permutation merger. For a future ordinary-Aut instruction, an interacting prime pair must break the valuation decoder in a controlled way, not simply create an extra unmarked order factor.
