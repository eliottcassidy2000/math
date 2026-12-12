# Hold-derivative inversion is primitive Fourier inversion plus Möbius descent

[Shannon's first hold derivative](https://github.com/eliottcassidy2000/math/commit/4d8e83a903d71d94a629e0b9f0bf173b12062ea7) gives an invertible primitive block B_d at each odd conductor d>1, with Euclidean inverse norm at most 2. Its off-diagonal conductor restrictions are also explicit. They are pushforwards rather than independent new Fourier operators.

Let L be the translated axis log derivative at no hold, with the normalization in Shannon's note. Let C_d(a) be its Fourier coefficient at the numerical frequency a/d, for signed units a at d. Put Y_d=B_d^(-1) C_d. Index any finite conductor candidate set by its downward divisor closure, excluding 1. Let P_(k→d) sum a vector over fibers of reduction of signed unit classes. Then
```
d Y_d = Σ_(k: d|k) P_(k→d)(k w_k),
d w_d = Σ_(k: d|k) μ(k/d) P_(k→d)(k Y_k).
```
Thus no additional ill-conditioned Fourier inversion is needed when descending across conductors.

Indeed the partial-fraction formula for K_k in Shannon's proof gives
```
K_k((k/d)b) = (k/d) K_d(b)
```
because the reduced phase in each summand is the same and only the leading k changes to d. At frequency a/d the contribution from a weight at a signed unit u modulo k is therefore (k/d) K_d(a/(u mod d)). Grouping by the reduced unit yields the first relation. The second is ordinary divisibility Möbius inversion, with composition P_(j→d) P_(k→j)=P_(k→d). The removed constant offset has no effect at primitive d>1.

## Exact amplification in a natural intermediate norm

Use folded total mass coordinates V_k=k w_k and U_k=k Y_k. Equip the disjoint conductor blocks with total ℓ¹ norm, i.e. sum of the absolute values of all signed-unit coordinates. On an arbitrary divisor-closed set S omitting 1 the exact operator norm of U↦V is
```
max_(k∈S) [2^ω(k) − 1_{k squarefree}].
```
Each fiber-sum is an ℓ¹ contraction. For an input supported in one block k the nonzero blocks in the inverse are precisely d>1 dividing k with k/d squarefree; their count is the bracketed number (the missing d=1 would have contributed only for squarefree k). For any one nonnegative basis input in that block, every such fiber-sum retains its total mass, and different destination conductors do not cancel in ℓ¹. This attains the upper bound. Hence the exact combined stage is not uniformly constant in size, even though each Fourier block is uniformly conditioned. Conversely its loss is only the displayed divisor-count factor, not a product of local inverse norms over a divisor chain.

This is a deterministic stability statement for errors **after** the known normalization and primitive block inversion, not for errors in raw probabilities. For example the singular factor from dividing by the tiny positive unperturbed Fourier amplitude is not priced here. In the primitive coefficients one can additionally use each inverse bound 2 in ℓ² and Cauchy–Schwarz per block before applying this exact conductor norm.
