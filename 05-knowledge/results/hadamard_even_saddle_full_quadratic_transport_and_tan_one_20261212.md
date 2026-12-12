# The full even saddle correction is a resolvent; Brualdi–Li costs tan(1)

This refines [the all-even two-score stability theorem](./hadamard_even_saddle_sharp_two_score_reads_all_even_orders_20261212.md). For a strongly connected tournament with r classes and bounded score variance, ||s||²=O(r), the true equal-size saddle penalty is
```
L(D)−log z₀ = [sᵀ (I+(K_H/k)²)^(-1) s] / (r k²) + O(r^(-5/2)).
```
Here k=(r−1)/2, s=D1−k1, K=(D−Dᵀ)/2, H=1-perp, K_H is the skew compression to H, and z₀=log(1+1/k). The error is uniform for a fixed bound on ||s||²/r. The formula explains why both s and Ds matter and captures all further skew transports at the same leading order.

## Solve the row-column matching problem once

Use the positive supported flow P_ij=D_ij/k·(1+u_i+v_j), solving
```
M (u,v) = R = (−s/k,+s/k),
M = [[diag(D1)/k,       D/k],
     [Dᵀ/k,          diag(Dᵀ1)/k]].
```
This makes P doubly stochastic. As in the previous note, M has a uniform gap off its exact constant gauge (1,−1), and differs by O(r^(-1/2)) from the comparison matrix M₀ with diagonal I and off-diagonal J/r+K_H/k and its transpose. The gauge-orthogonal solution has ||(u,v)||=O(r^(-1/2)), so it really is positive on the allowed arcs. The relative adjustments z_ij=u_i+v_j have total zero by balance, squared sum O(1), and sup norm O(r^(-1/2)). Expand their entropy to obtain
```
log k − h(P) = Rᵀ M⁺ R/(2r) + O(r^(-5/2))
             = Rᵀ M₀⁺ R/(2r) + O(r^(-5/2)).
```
The second equality uses the uniform gap and ||R||²=O(1/r). On H⊕H the comparison model gives u+v=(K_H/k)(u−v) and (I+(K_H/k)²)(u−v)=−2s/k. This proves the displayed resolvent formula for the entropy penalty. The Jensen bound from the previous note turns it into an upper bound for L(D)−log z₀ with the same leading term.

## A matching physical critical-point trial

Set y_i=exp(v_i) from that same solution, w_i=y_i/(Dy)_i. This is feasible exactly, since D diag(w) has the positive eigenvector Dy at eigenvalue 1. Its outgoing Perron transition probabilities are Q_ij=D_ij exp(v_j)/(D exp(v))_i. They agree with P up to relative O(r^(-1/2)) in edge ℓ² after scaling both by k, as follows. Let b=(s+Dv)/k. It has ℓ² norm O(r^(-1/2)); expanding exp(v) adds a remainder of ℓ² size O(r^(-1)), and applying D/k preserves that order. Expanding kQ_ij gives 1+v_j−b_i plus remainders with edge ℓ² size O(r^(-1/2)), since a row or column coordinate of ℓ² size O(r^(-1)) is broadcast at most r times. The row equation gives −b_i=(1+s_i/k)u_i, so the extra s_i u_i/k has row ℓ² size O(r^(-1)) as well. Both Q and P are uniformly comparable to 1/k on the arcs. Thus their average row KL(P||Q) is O(r^(-3)) by the quadratic bound.

By balance of P, its mean row KL to Q is exactly −h(P)−mean(log w_i): the v_j and normalization terms telescope entrywise. The resulting mean log w matches the entropy upper bound through order r^(-5/2). Composing with log log(1+w) instead of log w changes the difference from the benchmark by O(r^(-3)): the mean logarithmic weight shift and its mean square are both O(r^(-2)), as in the score-tilt proof. This proves the matching lower bound for L(D).

## Evaluate Brualdi–Li by one continued geometric ratio

For r=2n in the signed transitive double, s is the minus vector 1/√2. In pair coordinates K_H/k differs by O(1/r) in operator norm from diag(0,B/k), where B is the transitive n×n skew matrix (the off-block pairing identity is bounded before dividing by k). Both resolvents are uniformly invertible by the tournament skew norm bound. Hence the displayed quadratic form is
```
(1/2)·1ᵀ(I+(B/k)²)^(-1)1 + O(1).
```
The elementary transitive resolvent calculation from the uniform Perron analysis gives 1ᵀ(aI−B)^(-1)1=tanh(n·atanh(1/a)), as a rational-function identity continued away from its poles. With a=−ik, skew transposition gives
```
1ᵀ(I+(B/k)²)^(-1)1
  = a·1ᵀ(aI−B)^(-1)1
  = k tan(n arctan(1/k)).
```
Therefore the Brualdi–Li true exponential penalty is (tan(1)+o(1))/r². The uniform Perron trial sees tanh(1) instead. The change from a hyperbolic to a circular function comes from eliminating the two simultaneous row and column constraints; it is not an analogy or an additional hypothesis.
