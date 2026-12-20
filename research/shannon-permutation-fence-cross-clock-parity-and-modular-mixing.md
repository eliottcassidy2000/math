# Parity is the only exact uniform cross clock

Take a full permutation chart on N=n! states, and split its n labels into shores of positive sizes r,s. Let C count cross-shore swaps in a uniform spanning tree. Write d_C=rs, d_I=binom(r,2)+binom(s,2), and d=d_C+d_I. [Gauss's parity law](https://github.com/eliottcassidy2000/math/blob/c49b8240e15be65dd0b1e3f877ed9cc8ad0c9ab5/research/gauss-full-permutation-fence-uniform-prime-parity.md) makes C mod 2 exactly fair for n≥4. For every modulus m≥3, C mod m is **never exactly uniform**, but the error is exponentially small on a wide range of moduli. Explicitly, put B=N d_C d_I/(4d²). Then
```
Var(C) ≥ B,
d_TV(C mod m, uniform) ≤ (1/2) Σ_(1≤k<m) exp(−2B sin²(πk/m)).
```
In particular if m=o(√B), the distance is O(exp(−8B/m²)) with an absolute constant for sufficiently large B/m². This statement concerns the scalar cross clock; it does not claim joint mixing of several named counts.

## Proof

Let L_C and L_I be the two unweighted color Laplacians. The total transposition sum is central on the symmetric group and the sum of the two internal shore transposition sums is a difference with the cross sum. Thus L_C and L_I commute, and both are positive semidefinite. In a common basis let (x_i,y_i) denote their eigenvalues off the constant vector (the whole graph is connected). Weighted Kirchhoff gives
```
E[z^C] = prod_i [(y_i+x_i z)/(x_i+y_i)].
```
Each factor is a Bernoulli generating function. Its finite roots are nonpositive real numbers; its unit-circle zeros can therefore only be −1. For m≥3 a primitive m-th root is not real, and the first Fourier coefficient is nonzero, precluding exact uniformity. This is a structural obstruction, not a divisibility check on the tree count.

The sum of the two Laplacians has norm at most 2d. In consequence
```
Var(C) = Σ_i x_i y_i/(x_i+y_i)² ≥ tr(L_C L_I)/(4d²).
```
The trace equals N d_C d_I: both graphs are regular, their adjacency matrices have zero diagonal, and no physical edge has both colors, so the trace of the product of the two adjacency matrices is zero. For any Bernoulli with parameter p, its unit-circle squared modulus is 1−4p(1−p)sin²(θ/2). Taking products yields the stated Fourier bound and inversion gives the variation estimate. Finally sin(πk/m)≥2 min(k,m−k)/m, so the Fourier sum is at most twice a Gaussian series; when B/m² grows, that series is bounded by a constant times its first term.

The [Johnson extremal boundary](https://github.com/eliottcassidy2000/math/blob/1df6be9ce10dbde80cdbfcc5b672a9df667555a0/research/shannon-permutation-fence-balanced-shore-support-and-minimum.md) locates the least possible C. The [nested Young counts](https://github.com/eliottcassidy2000/math/blob/b5a24992cb7701c148bca1ae6a65ac26ac161b4b/research/shannon-gilbreath-full-permutation-fence-tree-young-marks.md) and [restricted rook spectrum](https://github.com/eliottcassidy2000/math/blob/ba4b1834e1ae5b2f02f5c8b1f8394b09b65c4eba/research/gilbreath-restricted-fence-rook-spectrum-and-joint-tree-law.md) are other settings where weighted tree factors separate an exact support or bit from quantitative noise. No assertion about consecutive primes is involved.
