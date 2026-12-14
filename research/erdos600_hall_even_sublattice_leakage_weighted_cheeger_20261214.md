# Sparse Hall windows: the exact leakage is a weighted edge boundary

Start from [the alternating binary sparse window](https://github.com/eliottcassidy2000/math/blob/e14a57663048c3f932994b3465f85e768a3da648/research/erdos600_hall_green_factor_two_sharp_sparse_windows_20261214.md). In d exponent dimensions, after the usual twist let the walk jump by +e_i with probability p_i and by −e_i with probability q_i, all strictly positive and summing to one. The allowed set is any finite nonempty subset of the coordinate-even lattice: write it 2S for S⊂Z^d. Every step exits, but its exit address can be shared by two allowed sites. With a=1+δ, the exact full-output amplification is
```
C(2S) = 1/(a+h_mu(S)).
```
Here put ρ_i=p_i/q_i, μ_x=product_i ρ_i^(x_i), and for each coarse oriented lattice edge (x,x+e_i) give its **undirected** boundary the mass p_i μ_x=q_i μ_(x+e_i). Then h_mu(S) is the smallest weighted edge boundary divided by μ-volume over nonempty subsets of S, with edges to all of Z^d counted. In particular the Green lifetime is a^(-1), but this extra term detects shared exits.

## Proof by a common sign and layers

The inside output is a times the input: no jumps stay in 2S. The exit address 2x+e_i receives contributions p_i u(2x)+q_i u(2x+2e_i), up to the harmless global sign. Each exit midpoint has exactly these possible two parents, because parity of its odd coordinate specifies i. The reverse triangle inequality gives a lower bound |p_i |u(2x)|−q_i |u(2x+2e_i)||. All these lower bounds can be attained simultaneously by the alternating coarse sign (−1)^(sum x_i); the coarse lattice is bipartite. Set |u(2x)|=μ_x b_x, with b≥0 and zero outside S. The leakage is now exactly the weighted variation sum_(x,i) p_i μ_x |b_x−b_(x+e_i)|. Writing each absolute difference as the integral of the boundary indicator of {b>t} gives that variation as the integral of the weighted perimeter. The input norm is the integral of μ({b>t}) over the same t. Their ratio is at least h_mu(S), and equality is realized by the indicator of a minimizing set. This proves the formula for arbitrary shapes and holes. For rational jump probabilities the extremizer becomes an admissible pair of integral Hall profiles after clearing the finitely many mass and slope denominators; the exact norm ratio is unchanged.

## Explicit sharp answer on every rectangular sparse window

For S a coarse box with side sizes n_i, put
```
h_i(n)= (p_i−q_i)(ρ_i^n+1)/(ρ_i^n−1)   if p_i≠q_i,
h_i(n)= 2p_i/n                         if p_i=q_i.
```
Then h_mu(S)=sum_i h_i(n_i). Indeed each line in direction i is a weighted one-dimensional path. Any interval [l,u] of length n has boundary mass q_i ρ_i^l+p_i ρ_i^u (times the constant from other coordinates), and its volume is sum_(j=l)^u ρ_i^j; division gives exactly h_i(n). A disconnected subset of the line is a union of intervals, and the ratio is their volume-weighted average. Since h_i(n) decreases with n, every nonempty section of any subset of S has boundary per mass at least h_i(n_i). Sum sections and then directions. For the full box these ratios all attain equality. Thus the optimum input is the coarse checkerboard with geometric magnitudes μ on the entire box.

At balance this recovers Shannon's d=1 leakage 1/n. Under fixed bias the leakage in direction i tends instead to |p_i−q_i|: shared exits cannot cancel the net one-way current. If p_i and q_i approach each other, the exact rational expression gives the crossover whenever n_i |log ρ_i| is of order one. The result concerns the full output of an isolated allowed set, not a new extremal bound for Erdős #600.
