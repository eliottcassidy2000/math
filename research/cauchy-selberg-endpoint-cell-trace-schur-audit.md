# At the Selberg degree endpoint the dyadic operator bound can use Schur summation

> **Correction (2026-12-18): supplied by a known theorem.** The prime lower bound left conditional in this note is available. The final page of [Baker–Harman–Pintz, The Difference Between Consecutive Primes, II](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) gives at least a fixed positive fraction of the expected prime count at exponent 21/40, not merely prime existence. Subdivision supplies the bound on all cells of length comparable to X^(17/30). At exponent 21/40 itself one may choose reconstruction cells with a sufficiently large fixed comparison constant, so a rightward Baker–Harman–Pintz window fits even at the top of a dyadic block. The same cell trace and Schur calculation then give the sampling-stage endpoint d=80/19, as in the [parallel check](https://github.com/eliottcassidy2000/math/blob/10159366985f35f79cb8d32495ed4263f8d3c1e1/research/heraclitus-selberg-marked-reconstruction-bhp-endpoint-80-over-19.md), with all remaining manuscript premises still to be independently audited. This does not verify the full construction or settle Gilbreath.

This is a check and refinement of the sampling step in [Shaibat, Real degrees in the Selberg class, v1](https://hexagonmath.org/pdf/2612.03803v1), Lemma 3, Proposition 4, and (11), (14)–(17). The preprint’s global construction is proposed and awaits independent specialist verification. The result below is conditional on the endpoint prime lower bound and uses the paper's transform inequalities as premises; it is not an independent full audit.

**Analytic refinement.** At d=60/13, rho=13/30, h=17/30, the high-output error operator still has norm O(M^(-2alpha)), assuming the uniform cell masses and the transform bounds of the manuscript. The cell-average coefficient decay and the low-output estimates then retain their stated roles. The argument does not require changing the equal prime weights.

## Keep the cell mass in both estimates

Write L(X)=1+max(0,log X), Y=sqrt(M), and v=(XZ/M^2)^(1/d) for a transform block from dyadic input Z to dyadic output X. For X≥Y, every output cell I has length H comparable to X^(1-rho). The paper's cell bound is m(I)≪ X^(2alpha) H / L(X)^4. For any continuous u on I, the difference between u and its equal-prime mean is at most twice sup_I |u|. The elementary interval trace inequality, used at the **cell length H** rather than at unit length, gives
```
sup_I |u|^2 <= H^(-1) ||u||_{2,I}^2 + 2 ||u||_{2,I} ||u'||_{2,I}.
```
Multiply by m(I), sum on cells, then use Cauchy–Schwarz and the paper’s transform bounds ||u||_{2,X} ≤ ||b||_2 and ||u'||_{2,X} ≪ (v/X)||b||_2. In the derivative-only estimate use |mean(u)-u(x)|≤sqrt(H)||u'||_{2,I}. Both now preserve the full L(X)^(-2) on the output norm. Passing from the weighted input to ||b||_2 contributes Z^(-alpha)L(Z)^2, so
```
||E_(X,Z)|| ≪ (X/Z)^alpha (L(Z)/L(X))^2 min{ v X^(-rho), sqrt(1+v X^(-rho)) }.
```
This estimates the continuous component and all integer atoms above Y together. The bound at the isolated atom 1 below Y uses the original unit-length trace, not this cell argument.

## On the endpoint diagonal, sum rows and columns instead of all blocks

At d rho = 2, put r=Z/(M^2 X). Then v X^(-rho)=r^(1/d), so the block bound is
```
M^(-2alpha) (L(Z)/L(X))^2 times
  O(r^(1/d-alpha))  if r<=1,
  O(r^(1/(2d)-alpha)) if r>=1.
```
Choose 1/(2d)<alpha<min(1/d,h/2), for example 1/7. Because X≥sqrt(M), the log ratio is O(1+|log r|), uniformly in M large. The remaining envelope decays geometrically in both directions on the dyadic log-scale. For fixed X, and separately for fixed Z, successive block positions move r by factors of two. Thus every row and every column sum of block norms is O(M^(-2alpha)). The elementary ℓ² Schur test gives the claimed norm over the orthogonal dyadic blocks. Compare this with summing all block norms, which loses the endpoint diagonal. The continuous output below Y and the atom at one are treated as in Proposition 4; their geometric sums still converge with this alpha. The same local uniform convergence argument identifies the exact atom values for the Gaussian family.

## Precisely what arithmetic remains

For the manuscript’s equal-weight averaging to be bounded and its individual prime coefficient bound to hold, it suffices to have N_I ≫ H/L(X) uniformly in the endpoint cells of length H comparable to X^(17/30). [Guth–Maynard's stated short interval theorem](https://arxiv.org/abs/2405.20552) gives the needed asymptotic with a strict positive exponent margin, not this exact uniform endpoint lower bound.

For upper cell mass, one need not assume a second prime **lower** bound on divided intervals. Use the [Montgomery–Vaughan upper-bound sieve](https://doi.org/10.1112/S0025579300004708) in the paper's large-factor decomposition n=qp, q≤2X^delta, choosing a fixed 0<delta<h/2. The divided interval has polynomial length H/q, hence log(H/q) ≍ log X and its prime count is O(H/(q L(X))). The remaining composites are split into two factors of size at least X^(delta/2), giving the original L(X)^(-6) weight by complete multiplicativity. Thus the original m(I) upper bound holds at this choice of h, without assuming a divided-interval asymptotic. None of this supplies the missing endpoint prime lower bound. It also does not give a new theorem about actual Gilbreath wall values, which are not smooth traces controlled by the derivative estimate.

## Three archival mechanisms

- [July Krylov archive](https://github.com/eliottcassidy2000/math/commit/092c49a97649a00dbc8ab402dcb4f52a1613afe0): keep the operator and its input/output registers rather than collapsing to a total budget.
- [September bounded-rank Collatz comparison](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af): a local improvement can remove an analytic loss without changing the underlying arithmetic obstruction.
- [November two-block junction estimate](https://github.com/eliottcassidy2000/math/commit/18d54278b9c1da786249c40c52fd6bfb54d76c05): track the seam between blocks. In this case the decisive seam is Z comparable to M²X and its bounded row/column overlap, not a sum over the whole grid.
