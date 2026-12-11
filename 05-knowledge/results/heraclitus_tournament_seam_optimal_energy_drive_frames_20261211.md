# Optimal energy-limited drives for the binary Walsh seam reader

The [binary Walsh load bank](https://github.com/eliottcassidy2000/math/commit/c787e8437ca53b5e0a756990064a6aa246205fe6) controls the error in extracting a mixed coefficient, not the strength of that coefficient. Here the drives, rather than the binary loads, are optimized. The archive [tournament Gram/seam splice](https://github.com/eliottcassidy2000/math/commit/9236511148700ffdce573cf834582300d8378735) motivates separating a read invariant from the direction it fails to see.

Let (m\ge2) children have common size (s). For real child drives (u,v\in\mathbb R^m) impose \(\|u\|_2,\|v\|_2\le1\). The Walsh bank extracts the entry
```
c_ij = s² w_ij b_ij,     w_ij = u_i v_j − u_j v_i,
b_ij = B_ij − B_ji ∈ {−1,+1}.
```
If instead each drive has unit Euclidean norm on the full (sm) vertices, divide both child drives by √s, so (s^2) becomes (s) in every signal formula below.

## One drive pair: exact worst-edge optimum

The largest possible (\min_{i<j}|w_{ij}|) is
```
(2/m) sin(π/m) .
```
Realize it with (u_j=\sqrt{2/m}\cos(\pi j/m)), (v_j=\sqrt{2/m}\sin(\pi j/m)) for (j=0,\ldots,m-1). Both norm equalities and orthogonality follow from the geometric series on the (m)-th roots of unity. The smallest pair coefficient is the adjacent-direction determinant, including across the projective seam.

For the upper bound, let (r_i=\|(u_i,v_i)\|). A zero vector or repeated direction gives zero margin. Otherwise arrange their directions on the projective circle in cyclic order, and let the consecutive gaps be (g_i>0), summing to π. Each consecutive determinant has magnitude (r_i r_{i+1}\sin g_i) (with the adjacent edge counted twice when (m=2)). Their geometric mean bounds the worst edge from above. The radial factor is ((\prod_i r_i^2)^{1/m}\le2/m) by the norm budget. The angular factor is at most (\sin(\pi/m)) by strict concavity of log sin. Equality forces equal radii, equally spaced projective directions, and saturated budget. Thus, up to relabeling, per-child signs and a common planar rotation or reflection, the extremizer is unique. In the unknown-quadratic model of the Walsh bank, the optimal adversarial per-read tolerance is therefore the strict threshold (s^2\sin(\pi/m)/(2m)); this does not assert sharpness for physically constrained nuisance terms.

## Several drive pairs: exact equalization of squared signal

For (R) drive pairs run the same Walsh bank (with separate independent noise) on each. Define the squared edge signal budget without the size factor as (D_{ij}=\sum_{k=1}^R(w_{ij}^{(k)})^2). Cauchy–Binet gives
```
sum_{i<j}(w_ij^(k))² = ||u^(k)||²||v^(k)||² − <u^(k),v^(k)>² ≤ 1.
```
Hence (\min D_{ij}\le R/\binom m2). **Equality** is realized by the Fourier family with
```
u_j^(k) = sqrt(2/m) cos(πkj/m),
v_j^(k) = sqrt(2/m) sin(πkj/m).
```
For all (m) take (k=1,\ldots,m-1); for odd (m), take only (k=1,\ldots,(m-1)/2). Each pair is orthonormal. For each nonzero difference (j-i\bmod m), the full sum of squared sines is (m/2) by the roots-of-unity sum, giving (D_{ij}=2/m). When (m) is odd each term pairs with the identical square at (m-k), so the half bank gives (D_{ij}=1/m). For even (m) one can likewise use just the distinct frequencies (1,\ldots,m/2) by repeating every nonterminal bank twice and the (m/2) bank once. This saves distinct drive settings, not read count.

For (T) binary load settings per bank and independent equal-variance read errors σ², the Walsh estimator of each (c_{ij}^{(k)}) has variance (16\sigma^2/T). Combine them with weights proportional to (w_{ij}^{(k)}), dividing by (s^2D_{ij}), to estimate (b_{ij}). Its variance is (16\sigma^2/(Ts^4D_{ij})). In the arbitrary-nuisance quadratic model this is the minimum linear unbiased variance at fixed drives: the coefficient of each edge must be read in its own orthogonal Walsh character in every bank, and the remaining scalar minimum follows by Cauchy–Schwarz. Thus the Fourier banks achieve the averaging bound simultaneously for every edge, even though the best one-bank weakest-edge squared signal is only of order (m^{-4}). The result optimizes energy-normalized real drives; it is not an integer-amplitude construction or an adversarial-noise claim for the multi-bank estimator.

A direct numerical check of the explicit squared formula at every edge for orders 2–41 gives maximum discrepancy below (2\cdot10^{-16}); the geometric-series proof is exact.
