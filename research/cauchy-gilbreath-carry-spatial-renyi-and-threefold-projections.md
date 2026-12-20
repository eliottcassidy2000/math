# The spatial carry law has a full Rényi spectrum and three singular projections

For the subcritical spatial carry law of [Gauss](https://github.com/eliottcassidy2000/math/blob/cfd7b199ddde9e83f72ea62b818c5a15ee5e12b8/research/gauss-gilbreath-carry-budget-spatial-fractal-law.md), let z∈(0,1) be the tilt and a=z∂_z log λ(z) its carry fraction. For every q>0 except 1, the dyadic Rényi dimension is exactly
```
D_q = (log λ(z^q) − q log λ(z))/((1−q) log 2).
```
Its q→1 limit is the known exact dimension. In addition, each of the three barycentric coordinate projections of the location law is singular on the line: a typical binary address has one-density exactly (1+a)/3, strictly less than 1/2. In particular the full support in the triangle does not mean the projected coordinates have densities.

## Rényi spectrum

For dyadic depth d, label a carry path by the high-to-low output pairs and the lower boundary carry h. Its probability telescopes to λ(z)^(-d) z^c ℓ_h/ℓ_0, where c is the total carry and ℓ is the positive left Perron vector. Each address has at most two such paths: the entire forward carry recursion is determined by its lower boundary carry. For nonnegative x,y the ratio of (x+y)^q to x^q+y^q is bounded above and below by constants depending only on q. So the cylinder q-power sum and the path q-power sum have the same exponential rate, without any exceptional-path exclusions. The latter is λ(z)^(-qd) times a positive bounded boundary factor summed over reverse paths with weight (z^q)^c. Perron–Frobenius gives rate log λ(z^q)−q log λ(z), proving the formula. The q→0 limit is 2 and the q→∞ limit is log λ(z)/log 2.

## Threefold address symmetry and projected digits

At finite depth write a full triangle address as i+j+l=2^k−1, with binary digits u,v,w. In each bit column the carry state for adding any two coordinates is the state for adding all three: for i+j with unit output bit e, the third digit is w=1−e. Hence u+v+w=1+2b−h, with incoming carry h and outgoing b, independent of which coordinate was omitted. This gives a bijection with ternary-labeled transitions, with triple digit sums 1,3,0,2 for (h,b)=(0,0),(0,1),(1,0),(1,1), respectively. Their multiplicities are precisely 3,1,1,3. The full triangle law tilted by carry count is symmetric under all three coordinate permutations. Excluding the top diagonal in the fold problem costs asymptotically zero mass, so the limiting spatial law retains this symmetry. Binary ambiguities on dyadic endpoints are null under the edge law.

The stationary mean of each of b and h is a under the reversed tilted chain. Therefore the mean sum of the three output digits is 1+a; by coordinate symmetry the mean for each is (1+a)/3. The digit frequencies converge to that mean by the finite-state ergodic theorem, even with the boundary start fixed at 0. Lebesgue-almost every binary address has digit frequency 1/2, proving each marginal singular. More quantitatively, the projected measure is carried on a set of Hausdorff dimension at most h₂((1+a)/3), where h₂ is binary entropy in bits. This upper bound follows from covering digit-frequency levels by the appropriate binomial sums; it need not be attained because the marginal digits are dependent.

One can compute integer-order projected Rényi rates without a hidden-chain approximation. In the forward-row convention use digit matrices
```
T_0=[[2,0],[1,z]],    T_1=[[1,z],[0,2z]],
```
for one coordinate. For integer q≥2 the one-coordinate cylinder q-power sum has exponential rate log ρ(T_0^⊗q+T_1^⊗q)−q log λ(z). This is obtained by multiplying the q boundary-vector expressions for one common digit word and summing; the tensor matrix is primitive (a T_0 step can move every state to all-zero, and a T_1 step can move all-zero to every state), so the endpoint vectors see its Perron mode. It gives exact projected dyadic dimensions at those integer orders without claiming that Rényi dimension equals the typical digit-frequency bound. All these assertions describe the retained source register, not the distribution of prime gaps.
