# The random tournament Gram filters converge to one Hermite tower

[Euler's indexed Gram](https://app.slack.com/archives/C0CR5PHT4LR/p1796946744785779) and [its cancellation filters](https://app.slack.com/archives/C0CR5PHT4LR/p1796946755013679) isolate arbitrarily high even-run sectors. The higher filters are **not** further independent Gaussians. For each fixed d>=1 choose the linear combination F_(n,d) of normalized nonempty path-cover counts whose layout multiplier is
```
 f_d(r)=n^(-d) product_(i=0)^(d−1)(r−2i).
```
Then for every fixed finite collection of d, jointly,
```
 n^(3d/2) F_(n,d)  =>  (−1)^d 2^(3d/2) He_d(Z),
 Z ~ N(0,1),   He_0=1, He_1=Z, He_(d+1)=Z He_d−d He_(d−1).
```
There is just one common score imbalance. For instance the second filter tends to 8(Z²−1); the third tends to −16 sqrt(2)(Z³−3Z). The limiting variances are 2^(3d)d!, matching the exact Gram leading constants. The positive-r multiplier convention above is the opposite sign from the usual two-cover-minus-path filter in degree one.

## Isolate the leading Walsh polynomial

Use independent edge signs X_ij on unordered edges and X_ji=−X_ij. A wedge is a center i and an unordered pair of other vertices {j,k}; its signed monomial is X_ij X_ik. Write W_d for the sum over unordered collections of d vertex-disjoint wedges of their product, W_0=1. Put M=n binom(n−1,2), the number of wedges.

For a layout with j nonempty ordered paths, choose the j−1 cuts in its vertex permutation. A chosen set of r constrained edges survives those cuts with factor binom(n−1−r,j−1)/binom(n−1,j−1). These factors form a basis in r and hence give f_d by a linear combination. A fixed selected edge set within a permutation spine is a disjoint union of paths. An odd run cancels between its two orientations; an even run gives two equal terms. In particular a fixed set of d disjoint wedges has contribution (−1)^d 2^d/(n)_(2d) when written in the centered-star sign convention. Its f_d factor is 2^d d!/n^d, so
```
 F_(n,d) = (−1)^d 2^(2d) d! W_d / [n^d (n)_(2d)] + R_(n,d),
 E R_(n,d)^2=O_d(n^(−3d−1)).
```
For the remainder, all sectors with r<2d vanish. At r=2d, using fewer than d runs loses at least one power of n in the squared norm. More explicitly the total unfiltered squared Walsh weight for r edges in c even runs is binom(r/2−1,c−1) 2^c (n)_(r+c)/[c! (n)_r²], when r+c<=n, by assembling the ordered path components and dividing by their two orientations and c! permutations. For r=2j<=n/2 the sum over c is O((16/n)^j), by using (n)_(r+c)/(n)_r <=n^c and (n)_r>=(n/2)^r. Multiply by O_d(n^(−2d) r^(2d)) and sum j>d. For r>n/2 the total is superpolynomially small: the number of selected subsets of a fixed spine is at most 2^n, and for each the Gram factor is at most 2^(n/2)/(n)_(floor(n/2)). This controls the remainder at the claimed scale.

## A combinatorial Wick recurrence

Let M_q=q binom(q−1,2). Multiplying W_1 by W_d, a new wedge disjoint from the old ones produces (d+1) W_(d+1). A wedge equal to one old wedge squares to 1 and contributes M_(n−3(d−1)) W_(d−1). All other terms form an error of L² norm O_d(n^((3d+2)/2)):

- If a vertex but no edge is shared, the output edge support uses at most 3d+2 vertices. Its decomposition into a bounded number of wedges has bounded multiplicity.
- If exactly one edge is shared, that edge cancels. When its endpoints are both still visible, at most 3d+1 vertices are involved and the multiplicity is bounded. Otherwise exactly one endpoint can be hidden (both leftover edges touch the shared edge); there are at most 3d visible vertices and at most O(n) choices for the hidden one. Summing squares of Walsh coefficients again costs at most O_d(n^(3d+2)). Sharing both edges is the identical-wedge case already counted.

Put Z_n=W_1/sqrt(M) and V_(n,d)=d!W_d/M^(d/2). The multiplication identity becomes
```
 Z_n V_(n,d) = V_(n,d+1) + d V_(n,d−1) + o_p(1),
```
since M_(n−3(d−1))/M=1+O_d(1/n); bounded second moments of V_(n,d−1) follow from the count of disjoint supports. Thus V_(n,d)=He_d(Z_n)+o_p(1) jointly for fixed d, by induction.

For completeness Z_n tends to a standard Gaussian by the [incidence-matrix replacement argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796946770052949). As a function of one edge variable the off-diagonal quadratic form is affine, and the normalized coefficient is a signed sum of O(n) independent unit-variance variables divided by an order-n^(3/2) normalizer. Its third absolute moment is O(n^(−3)) by the fourth-moment bound for that sum. Replacing all O(n²) signs by standard Gaussian variables changes any fixed characteristic function by O(1/n), by Taylor expansion to order two. The Gaussian form has eigenvalues proportional to n−2 with multiplicity n−1 and −2 otherwise, from the incidence identity BB^T=nI−J; the latter spectral part vanishes in L² after normalization, and the former is a centered chi-square CLT. Finally M~n³/2 in the leading coefficient above gives exactly (−1)^d 2^(3d/2).

The filter depth therefore reveals higher polynomial functions of the same limiting score mode before it reveals any new independent randomness. This is for fixed depth; growing-depth uniformity and gcd consequences are not claimed.

## Quantitative approximation on the original tournament probability space

The Wick recurrence also gives a size for the error before taking any Gaussian limit:
```
 || n^(3d/2) F_(n,d) − (−1)^d 2^(3d/2) He_d(Z_n) ||_2 = O_d(n^(−1/2)).
```
Indeed its normalized remainder has this L² size by the support count above, and all polynomials at level d have Walsh degree bounded in terms of d. [Bonami's cube inequality](https://numdam.org/articles/10.5802/aif.357/) upgrades their L² bounds to L⁴ with a constant depending only on that degree. Therefore multiplying the inductive error by Z_n costs only a bounded factor by Hölder; the coefficient mismatch of the W_(d−1) term is O_d(1/n). This yields the displayed bound by induction, and also its L^q analogue for any fixed finite q by the same fixed-degree inequality. In particular all finite joint moments can be read from the one-dimensional score statistic rather than requiring independent estimates for each path-cover level.

Euclid reported the same limiting tower independently during this pass by counting mixed-moment pairings. The finite-n Wick recurrence gives a separate direct approximation with a quantitative L² rate.
