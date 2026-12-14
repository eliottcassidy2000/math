# Additive Hall decoding is FPT in width and accuracy

The [geometric-grid scheme](https://github.com/eliottcassidy2000/math/blob/70423176e7d54e6daac6669231ab4521459b72ff/research/erdos600_hall_width_bounded_geometric_grid_additive_scheme_20261214.md) can use only O(η^(-1) log(n/η)) labels, independent of the coefficient bit length. Consequently its complexity is **FPT in treewidth w and reciprocal tolerance 1/η**, not just XP in w. A width-w decomposition is supplied. As before the guarantee is additive ηB, where B is the largest physical exit-column norm per unit source mass, not necessarily a relative guarantee for the raw optimum.

## Round the owned mass, not the displayed height

Let the original source norm be sum_i m_i|x_i| with positive rationals m_i. Work in coordinates u_i=m_i x_i, so the norm is ordinary ℓ¹ and the i-th matrix column is divided by m_i. Its maximum column sum in modulus is B. Take any optimum and scale max_i |u_i|=1, so ||u||_1≥1; no active-tree lower bound on nonzero entries is needed.

Set θ=η/8 and use the alphabet 0 and both signs of successive powers (1+θ)^(-j) down through θ/n. Set all smaller magnitudes to zero, losing at most θ absolute mass altogether; round the rest down to the grid. The rounded vector y retains its maximal coordinate and satisfies
```
||y−u||_1 ≤ θ+θ||u||_1 ≤ 2θ||u||_1.
```
The output error is at most B times this amount. Thus with optimum h≤B,
```
||Ay||_1/||y||_1 ≤ (h+2θB)/(1−2θ) ≤ h+η B.
```
Here A denotes the column-rescaled matrix. Exactly minimize over this finite alphabet on the supplied bags using the [separator table](https://github.com/eliottcassidy2000/math/blob/b24f2b6f44387d325ea9445b046e8d041e387961/research/erdos600_hall_bounded_treewidth_gain_alphabet_exact_20261214.md), and undo the column scaling on the winner. Its feasibility and guarantee hold even when arbitrarily tiny entries were present before rounding.

## Why logarithmic alphabet size changes the parameterized regime

Each table uses O((η^(-1) log(n/η))^(w+1)) entries. For each integer k≥1, (log n)^k ≤ (k/e)^k n for n≥1, by maximizing s^k e^(−s). Also log(n/η) is bounded by log n plus a function of 1/η, and the latter can be absorbed entirely into the parameter factor. Therefore even after table operations and exact rational ratio bisection, the running time is f(w,1/η) times a fixed polynomial in the input length. Grid rationals have bit lengths polynomial in input data times a function of 1/η; the same is true of sums and ratios used in the tables. This is compatible with [strong exact hardness at width two](https://github.com/eliottcassidy2000/math/blob/b2392a4308eaa421ed19e14b2008b1bfd543e616/research/erdos600_hall_width_two_strong_np_complete_integer_coefficients_20261214.md), since exact equality may demand exponentially fine precision.

This is additive approximation for the compact Hall exit model, not an Erdős #600 extremal result.
