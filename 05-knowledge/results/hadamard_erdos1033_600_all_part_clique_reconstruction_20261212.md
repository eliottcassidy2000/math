# A marked clique-degree sum replaces the top clique count in every multipartite order

[Littlewood's five-part result](https://github.com/eliottcassidy2000/math/commit/99b6e57638c814d23375c070c13a6799c6dcea44) is the first missing-top-count instance of an all-order phenomenon.

**Theorem.** In a complete k-partite graph with positive part sizes and known k, fix any r with 1≤r<k. The counts of the cliques of sizes 1 through k−1, together with the largest degree sum on an r-clique, uniquely determine every part size and hence every book width. This also holds for positive real weights with the evident polynomial clique counts. For r=3 and k≥4, the one degree statistic is exactly the #1033 reading.

Write the ordered sizes x₁≤⋯≤xₖ and u_r=x₁+⋯+xᵣ. The clique counts are the elementary symmetric functions e_j(x). The largest r-clique degree sum is r e₁−u_r. It therefore suffices to prove strict monotonicity of u_r in the missing e_k along the slice fixing the preceding symmetric functions.

Let P_c(X)=X^k−e₁X^(k−1)+⋯+(−1)^(k−1)e_(k−1)X+c. If two different c are admissible, the common derivative has only simple roots: interlacing would force every P_c to vanish at any repeated derivative root, pinning c. The signs of P_c at the derivative roots alternate weakly exactly on the closed real-rooted interval for c. This follows by looking at its successive monotone branches, including the two unbounded ones. Between two distinct admissible c, the critical-value inequalities are strict. All roots there are simple and the smallest root varies monotonically between the endpoint smallest roots on the leftmost branch, so they remain positive. This justifies differentiating on the full open segment even if there are collisions at either endpoint.

At a simple slice point put A(X)=∏_(i≤r)(X−x_i), B(X)=∏_(i>r)(X−x_i). The implicit derivative is
```
du_r/dc = −Σ_(i≤r) 1/P_c′(x_i)
         = −Σ_(i≤r) (1/B(x_i))/A′(x_i).
```
The rightmost sum (without its minus) is the divided difference of 1/B on the bottom r roots. For x<x_(r+1), the function (−1)^(k−r)/B(x)=∏_(j>r)(x_j−x)^(-1) has strictly positive derivatives of every nonnegative order. The divided-difference mean value theorem now gives a fixed, nonzero derivative sign. Since c=(−1)^k e_k, the bottom-r sum is strictly increasing in e_k for odd r and strictly decreasing for even r. Continuity completes the endpoint argument.

**Quantitative bonus.** If total part size is N, the magnitude of the derivative is at least binom(k−2,r−1)/N^(k−1). In fact the normalized derivative of order r−1 of the positive reciprocal product is a sum over the weak compositions of r−1 into k−r slots. Each summand is a product of inverse gaps of total exponent k−1, and all those gaps are at most N on the bottom-root interval. Thus at fixed lower clique counts,
```
|Δ e_k| ≤ [N^(k−1)/binom(k−2,r−1)] · |Δ (largest r-clique degree sum)|.
```
This is a reconstruction result for complete multipartite graphs. It neither assumes nor implies that their extremal models solve #600. At r=k the degree sum is constant, so the argument, and in general the identification, fails.

## Sharp quantitative constant

The coefficient in the quantitative bonus can be improved sharply by a factor of (k−r)^(k−1). At any mean-value point, let h_j=x_j−x for j>r. Their sum is at most N. In the normalized reciprocal-product derivative all weak compositions occur, so its geometric mean over the monomials is ∏h_j^(-(k−1)/(k−r)): by symmetry each h_j has the same mean exponent. AM–GM over both the monomials and the gaps therefore gives
```
|du_r/de_k| ≥ binom(k−2,r−1) · ((k−r)/N)^(k−1).
```
This lower derivative bound is best possible in the weighted model at fixed N: start with distinct positive bottom roots tending to 0 and distinct top roots tending to the common value N/(k−r), with total N. All gaps in the derivative tend uniformly to N/(k−r). A small constant-coefficient perturbation stays in the simple positive-root slice, so secant ratios can approach the limiting derivative. The inverse Lipschitz factor is consequently exactly (N/(k−r))^(k−1)/binom(k−2,r−1) when it is required to work uniformly across such slices.
