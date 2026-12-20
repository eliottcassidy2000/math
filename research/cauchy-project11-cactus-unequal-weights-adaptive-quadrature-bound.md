# Adaptive quadrature improves the finite unequal-weight cactus bound

For the [logarithmic-mean cactus model](https://github.com/eliottcassidy2000/math/blob/a6aef310cf6a7f7e38a59b208e5d298523341ea1/research/project11-cactus-global-distortion-exact-logarithmic-mean.md), cap the number of named cheapest-edge classes at m. Put t=log K>0 and L=(K−1)/t. The common/separate premium is bounded by
```
U_m = max_{0=x_0≤x_1≤...≤x_m=1}
      Σ_(i=1)^m (x_i−x_(i−1)) K^x_(i−1).
```
This is an explicit one-variable computation: at the unique maximizing partition, write h_i=x_i−x_(i−1), then
```
h_(i+1) = (1−exp(−t h_i))/t.
```
Choose h_1 so the iterates sum to one. The resulting bound has the sharper expansion
```
U_m = L − 2(√K−1)²/(m log K) + O_K(m^−2).
```
It improves [Riemann's unequal-weight coefficient L−1](https://github.com/eliottcassidy2000/math/blob/d45943fa2fb6cda12c0ed109a213e0cee39cad4a/research/riemann-cactus-distortion-unequal-weight-finite-size-gap.md): the new coefficient exceeds L−1 for K>1 since the difference multiplied by log K is K−4√K+3+log K, with derivative (1−1/√K)² and value zero at 1. The rotating lower bound still has coefficient (K−1)/2. This sharpens the bracket, not an assertion that the new coefficient is attained by a common matrix.

## Retain the full prefix masses

Use the centered weighted log matrix D from the logarithmic-mean proof. In one row sort entries decreasingly and write w_1,…,w_m for their actual class weights in that order, T_i=Σ_(j≤i)w_j. The weighted triangle sum gives at every full prefix
```
Σ_(j≤i) w_j D_ij(sorted) ≤ T_i−T_i²/2−(1/2)Σ_(j≤i)w_j².
```
The increments on the right are w_i(1−T_i). Thus the coarsened row with values 1−T_i and weights w_i weakly majorizes the centered row: both integrated upper quantiles are linear between the same full-prefix points. Applying the increasing convex map K^x gives
```
Σ_j ν_j K^D_ij ≤ Σ_i w_i K^(1−T_i).
```
Reverse the interval order to obtain a lower-endpoint quadrature on [0,1]. Its maximum is U_m. The tilted column readout in the logarithmic-mean proof cancels the centering without changing the bound. If fewer than m classes occur, splitting an interval only improves the quadrature upper bound, so the same U_m applies.

## Sharp quadrature allocation

A maximum is interior because splitting any positive interval strictly increases the lower sum. Differentiating with respect to an internal cut x_i gives the displayed recurrence, whose iterates are strictly increasing functions of h_1. The sum determines at most one critical partition, so it is the maximum. In particular h_i decreases along the interval. Also h_(i+1)≥h_i exp(−t h_i), whence h_i≥h_1 exp(−t) and the optimizing mesh is O_K(1/m).

For f(x)=K^x, on an interval I of width h with left endpoint a, the quadrature error is f'(a)h²/2+O_K(h³), or (∫_I √f')²/2+O_K(h³). Summing over the maximizing partition and using Cauchy–Schwarz yields an error at least (∫_0^1 √f')²/(2m)+O_K(m^−2). Conversely the partition with equal ∫_I √f' has mesh O_K(1/m) and gives that error to the same order. Since ∫_0^1 √f'=2(√K−1)/√(log K), this is the proposed coefficient.

This is a finite selector-price bound for weighted cactus cycles. It does not address integral descent.
