# Sharp finite stability rates in the flat metric for distance-band labels

The [distance-band rigidity theorem](https://github.com/eliottcassidy2000/math/blob/6a55efaaf47ffdf4dee46c5afedaee5d6db20a7f/research/erdos935-diamond-high-resolution-interval-rigidity.md) reduces high-resolution pooling to a flat metric coordinate. In the resulting **flat** problem, let g_1,…,g_M be arbitrary fractional labels on [0,1] with Σg_i=1. Write λ_i=∫g_i, c_i for each mean, and D=Σ∫g_i(y)(y−c_i)²dy. Put ε=12M²D−1≥0. Then
```
Σ |λ_i−1/M| ≤ sqrt(ε/2),
Σ ||g_i−1_(I_i)||_1 ≤ 2 sqrt(ε/3)+2ε,
sup_x | M^(-1) # {i:c_i≤x} − x | = O(sqrt(ε)+1/M)   (0≤x≤1),
```
where I_i is the centered interval of length λ_i, allowed to extend outside [0,1]. Empty labels can take any center in [0,1]. The square-root error cannot be improved in general, even for deterministic partitions. These are finite rates for the flat surrogate, not finite-M rates for the unbounded entropy curve before the trimming step.

## Bounds

Let η_i be the mass of g_i outside I_i, so the L1 difference is 2η_i. Applying the packing remainder in the cited rigidity proof to all cells gives
```
M² Σ λ_i³−1 + 6M² Σ λ_i η_i² ≤ ε.
```
Since Σ Mλ_i=M, the first term is M^(-1)Σ(Mλ_i−1)²(Mλ_i+2). Cauchy–Schwarz gives the length bound. Cells with λ_i<1/(2M) have total mass at most ε: each such index contributes at least 1/2 to that sum before division by M. On the other cells Σ1/λ_i≤2M², so another Cauchy–Schwarz gives Ση_i≤sqrt(ε/3)+ε.

The sum of the interval indicators differs from the flat unit density by L1 mass at most 2Ση_i. To compare its cumulative mass up to x with the center measure of weights λ_i, only intervals crossing x can disagree. Their total mass is at most 2 max_iλ_i+2Ση_i because they are contained within max_iλ_i of x, and any overlap is already charged in the L1 error. Replacing weights λ_i by 1/M costs at most their L1 discrepancy, and max_iλ_i≤1/M+sqrt(ε/2). This proves the uniform grid rate.

## Examples showing sharp scaling

For even M, place consecutive intervals with lengths (1+h)/M for the first half and (1−h)/M for the second. Here ε=3h², the length discrepancy is h, and the middle center moves by h/2+O(1/M). So even exact intervals need not have absolute center errors better than square root.

For the shape bound start with equal intervals of length ℓ=1/M. Pair adjacent cells and, at each internal pair boundary, swap strips of width η=hℓ across that boundary. The new mass of every cell is still ℓ, and its center moves by η²/ℓ. Relative to the old centers, the cost increases by 2ℓη² per pair; recentering saves 2η⁴/ℓ. Thus ε=12(h²−h⁴). The L1 distance from the recentered intervals is at least 2h(1−h), from the original strip swap minus the interval translation. This proves square-root sharpness for the randomized-label bound already within nonrandom labels.

The result refines the interval-shape part of the [many-label pulse readout](https://github.com/eliottcassidy2000/math/commit/2d5494949babaf83a1bfa0c125bf4413d011e4f9). Transferring the rates to the original coefficient would additionally need quantitative control of the entropy tail and the local Taylor error.
