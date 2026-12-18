# Covariance wheel budgets: splitting length and stride costs at most one prime

The [pointwise covariance criterion](https://github.com/eliottcassidy2000/math/blob/ccca9314e2a5e36ee8b758c8fcd5a8b189e07b32/research/heraclitus-hardy-covariance-exact-missing-prime-tail.md) compares the worst starting-phase sum to
`B(H,s)=Σ_(p allowed, p∤Hs) p^(−3)`. Optimize this exact support functional subject to integer caps H≤A, s≤B with A,B≥1. The answer for the relaxed product budget is exact, and imposing the two caps separately loses **at most one cutoff prime**, regardless of how unequal the caps are.

Let p_1<p_2<... be the allowed primes and K be the largest index with Π_(i≤K) p_i≤AB. Write `R_K=Σ_(i>K)p_i^(−3)`. Then
```
combined budget Hs ≤ AB:           min B(H,s) = R_K;
separate caps H ≤ A and s ≤ B:    R_K ≤ min B(H,s) ≤ R_K + p_K^(−3).
```
If K=0 both minima are R_0. This is an exact claim for the support functional, not an exact constant for the worst-phase covariance itself.

**One budget.** A feasible support cannot contain K+1 allowed primes, because their product is at least the first K+1 primorial. Among sets of at most K, the first K give uniquely the largest removed mass. Choose H equal to that primorial and s=1.

**Two budgets.** Remove just p_K from the combined optimal support. The remaining total weight T, measured as the sum of log p, is at most log A+log B−log p_K. Pack primes into the first box until the next prime would not fit. If all primes fit, the second box is empty. Otherwise the first box has weight greater than log A−log p_K, since every remaining prime weighs at most log p_K. Hence the entire unplaced remainder fits under log B. Taking the products in the two boxes gives the required split. The proof needs no assumption about the proportion of the two sizes.

The one-prime allowance cannot be improved to zero uniformly. In the parallel-twin model where the first allowed primes are 5 and 7, take caps 6 and 6. Their combined cap 36 covers 5·7=35, but neither box can carry 7. The isolated loss in this example is exactly 7^(−3).

## Asymptotic height law and stability

With X=log(AB)→∞, write δ=1/2 for the split-prime quadratic model and δ=1 for the twins model. The [prime number theorem for the allowed progression](https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf) gives p_K∼X/δ and
```
R_K ~ δ³/(2X² log X).
```
The at-most-one-prime difference is O(X^(−3)), smaller by a factor O(log X/X) than the optimum. Thus separate bounds on the length and stride have the same leading optimum for B(H,s) as a single combined budget, even when one cap stays bounded.

There is also a useful necessary rigidity test. Put Y=p_K and λ=Y^(−3)/log Y. For any feasible support S and the primorial support P, subtract the two costs after pricing each log-unit of capacity at λ. The excess mass B(S)−B(P) is bounded below by the sum of `p^(−3)−λlog p` over missing p in P and `λlog p−p^(−3)` over extra p outside P, minus at most λ(log(AB)−Σ_(p∈P)log p). That slack is O(log Y), so the error is O(Y^(−3)). Therefore if B(S)−R_K=o(R_K), then for every fixed η>0 the misplaced prime log-mass outside the relative cutoff band [(1−η)Y,(1+η)Y] is o(Y). This parallels the [linked lag budgets](https://github.com/eliottcassidy2000/math/blob/77ce51e1ce3a3cd9e23d96cceb5e0dc7dc70a3ca/research/narcissistic-upper-sieve-edge-three-budget-89-over-600.md), but here the two freely chosen factors can share a single staircase to within one prime. No prime-count asymptotic follows.
