# The fair staircase has a multiscale Gaussian boundary field

The [sine law](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md) and [closed macroscopic correction](https://github.com/eliottcassidy2000/math/blob/1b768e48f487ba1c0222849d6a95f9f65177edfc/research/euler-staircase-macroscopic-variance-closed-endpoint-form.md) give count covariances. They also yield a **joint** Gaussian law for finitely many disjoint named bulk blocks, allowing polynomial gaps and sizes between microscopic and macroscopic scales.

Suppose the blocks stay in a fixed compact subinterval of the bulk after dividing by m. Normalize each centered count by sqrt(log m)/π. A block of size A with `log(1+A)/log m→α` has variance α in the limit. For two blocks of lengths A,B at gap G, with length exponents α,β and gap exponent γ defined in the same way, their limiting covariance is
```
−(min(α,β)−γ)_+/2.
```
Take G=0 for touching blocks. The normalized vector converges jointly to the centered Gaussian with this covariance matrix. Thus equal-size blocks separated by a smaller power gap retain a precise fraction of the touching-boundary correlation; comparable gaps lose the order-log covariance entirely.

For consecutive macroscopic blocks the law simplifies: assign independent standard Gaussians Z_i to the successive endpoints. The limiting count on the ith block is `(Z_i−Z_(i−1))/sqrt(2)`. This endpoint representation describes the leading fluctuations, not the finite constant covariance at separated macroscopic endpoints.

## Covariances from four contiguous windows

For any contiguous bulk interval of length A, the [alternating-kernel result](https://github.com/eliottcassidy2000/math/blob/9cb5f6e994e33a7eaa5e9ed34f3d1327c8e778bf/research/gilbreath-staircase-sine-variance-macroscopic-correction.md) gives `Var = log(1+A)/π² + O(1)`, uniformly in the fixed bulk, including empty and bounded windows. For disjoint blocks A,B and the intervening gap G, use the exact identity
```
2 Cov(A,B) = Var(A+G+B) − Var(A+G) − Var(G+B) + Var(G),
```
where each argument of Var is a contiguous count. On dividing by log m the four logarithms yield `max(α,β,γ)−max(α,γ)−max(β,γ)+γ=−(min(α,β)−γ)_+`.

## Joint Gaussian proof by a finite projection lift

For a real bounded function F on the observed board (diagonal matrix), a determinantal law with kernel K gives `E exp(z sum F_i X_i)=det(I+K(exp(zF)−I))`. Enlarge the board, extend F by zero, and lift K to the genuine orthogonal projection
```
P = [[K, sqrt(K(I−K))], [sqrt(K(I−K)), I−K]],   Q=I−P.
```
The new determinant is unchanged by block triangularity. The exact variance of this statistic is `tr(PFQFP)=||QFP||_HS²`.

For any fixed cumulant order k≥2, expand the log determinant on the range of P. Its terms are traces of words `P F^(a1) P F^(a2)…P F^(ar) P` with sum of exponents k. Replace every internal P between the individual F factors by I, obtaining the reference trace `tr(P F^k P)`. The reference coefficients cancel at k≥2: their scalar generating function is log(exp(z))=z. To bound each difference, expand both its traces by inserting P+Q at every position between single F factors where there is not already a P. Their common terms cancel, and any term left has a Q at one of the original forced-P positions. Every extra term has a Q between an initial and final P and hence contains two crossing factors PFQ and QFP; bound these in Hilbert–Schmidt norm and the other k−2 factors in operator norm. Therefore
```
|κ_k(sum F_i X_i)| ≤ C_k ||F||_∞^(k−2) Var(sum F_i X_i).
```
This derivation uses the same marked projection throughout, rather than treating adjacent counts as independent. Apply it to any fixed linear combination of block counts. Its variance is O(log m); after scaling, all cumulants of order at least three vanish, while the covariance calculation gives the quadratic limit. The moments converge to those of the moment-determinate Gaussian in every direction (or to the point mass when the limiting variance is zero). This proves the joint claim. The [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinguishes this exact common-frame lift from independent scalar summaries. This is the fair uniform-geodesic model, not actual prime adjacency.
