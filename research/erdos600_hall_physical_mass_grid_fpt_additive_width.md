# A physical-mass grid gives an FPT additive Hall decoder

Given a width-w tree decomposition and rational 0<η<1, the compact Hall leakage problem has an additive ηB decoder with running time
```
2^O((w+1) log((w+2)/η)) · poly(input).
```
Here B is the largest absolute output-column sum per unit source mass. This strengthens the [bounded-width geometric grid](https://github.com/eliottcassidy2000/math/blob/70423176e7d54e6daac6669231ab4521459b72ff/research/erdos600_hall_width_bounded_geometric_grid_additive_scheme_20261214.md) from XP to fixed-parameter in (w,1/η). There is no gain inventory, active-tree magnitude floor, or coefficient bit length in the number of labels. The proof also permits **arbitrary rational row arity** if every row's support is contained in a bag (equivalently, use a decomposition of the primal graph), and arbitrary positive rational source masses.

## Normalize mass, not the largest raw amplitude

Let M(x)=Σ m_v|x_v| and E(x)=||Ex||₁, optionally including nonnegative unary tolls as one-site exits. Set z_v=m_v x_v and divide each column v by m_v. Now the source norm is exactly ||z||₁ and the transformed output map has ℓ¹ operator norm B. Pick any optimum z with ||z||₁=1. This exists by compactness; do not use any algebraic certificate for its entries.

Choose δ=η/16. The common signed mass alphabet is 0 and both signs of (1+δ)^(−j), stopping at the first positive magnitude ≤δ/n. It has
```
L=O(1+δ^(−1) log(n/δ))
```
labels. Drop magnitudes below δ/n and round the survivors down to grid labels, preserving signs. The dropped coordinates cost at most δ in total mass; the relative rounding on the others costs at most δ. Thus ||z−z′||₁≤2δ, while 1−2δ≤||z′||₁≤1. By the triangle inequality and h≤B, where h is the optimum,
```
E(z′)/||z′||₁ ≤ (h+2δ B)/(1−2δ) ≤ h+ηB/2.
```
Every label assignment is a genuine physical input x_v=z_v/m_v, so the finite optimum cannot undercut h.

## Bags and the parameter bound

Use the [exact separator table](https://github.com/eliottcassidy2000/math/blob/b24f2b6f44387d325ea9445b046e8d041e387961/research/erdos600_hall_bounded_treewidth_gain_alphabet_exact_20261214.md) at a trial λ to minimize E(z)−λ||z||₁. Charge each row at a bag containing its entire support, and each mass exactly once. An assignment with negative cost is automatically nonzero. Start with a singleton as the feasible candidate with ratio ≤B and bisect on [0,B] to accuracy ηB/2, saving a genuine candidate at the upper endpoint. This takes O(log(1/η)) trial calls, each exact. If B=0 every nonzero vector is optimal. All labels are rational with polynomial bit length in 1/η, log n and the bits of η, and arithmetic additionally uses the original coefficients and masses.

The table size is L^(w+1) per bag. Crucially, for s=w+1,
```
(log(n+1))^s ≤ (s/e)^s (n+1)
```
by maximizing t^s e^(−t). Splitting log(n/δ)=log n+log(1/δ) and absorbing the latter into the parameter factor shows that this size is at most 2^O(s log((s+1)/η)) times a first power of n. The polynomial exponent in the claimed runtime is therefore independent of w. This is an additive bound in ηB; it does not give a relative approximation to arbitrarily small h and is compatible with the [exact width-two hardness result](https://github.com/eliottcassidy2000/math/blob/ce813fd5d68d343f325d46d0b4e7c6a2b16ac536/research/erdos600_hall_width_two_np_complete_20261214.md).

## A scope check on the common grid

For approximation of **all** normalized vectors in ℓ¹, the logarithmic dependence on n is real for a common scalar alphabet. For each k≤n consider the vector with k coordinates equal to 1/k and all others zero. Any alphabet approximating it within ε in ℓ¹ must have a label within ε/k of 1/k: otherwise just those k coordinates cost more than ε. For k from order 1/ε to n, choose multiplicatively separated k by a factor 1+O(ε) large enough that the required intervals are disjoint. For 0<ε≤1/8 this forces Ω(ε^(−1) log(nε)) labels when nε is sufficiently large. This is a lower bound for a universal normalized-vector rounding grid, **not** for the Hall decoder itself or for grids adapted to a given matrix.

Archive recipe: [the articulation LP](https://github.com/eliottcassidy2000/abstract-structures/blob/502fc2febd1992ee0451a7c03499dc52e042de15/abstract-concepts/hall-articulation-scalar-positive-folding-bipartite-blocks.md) separates source mass from transport coordinates; [marked readouts](https://github.com/eliottcassidy2000/abstract-structures/blob/afe93c0b88d71ac33b97ca4fae36db3a99b255e2/abstract-concepts/hall-simple-spanning-tree-sign-orthants.md) distinguish useful sign information from gratuitous magnitude menus; [the older dyadic Gram prolongation](https://github.com/eliottcassidy2000/math/blob/6c648841fecabceaf54c4639dc56de002dfff7de/05-knowledge/results/shannon_dyadic_gram_exact_prolongation_two_hidden_digits_20261212.md) is an example of compressing a read only after fixing the actual interface. Here the bag keeps the original rows and the compression is entirely in the physical mass labels.
