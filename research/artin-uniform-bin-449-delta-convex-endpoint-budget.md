# Convex endpoint accounting gives 449Δ on the original Artin grid

Keep the disjoint-microcell factor 640 and the common normalization from the [736Δ derivation](https://github.com/eliottcassidy2000/absolute-shtuka/blob/9d1dbe259d9b2255cd04e18c9d4d444ec28dabdb/research/artin-uniform-bin-736-delta-source-constant.md). Using the finite endpoint as in the [548Δ note](https://github.com/eliottcassidy2000/math/blob/852e97325702db9c00b068341e99e3913b90ac67/research/artin-uniform-bin-envelope-two-H-548-delta.md) and the convex trapezoid error gives the stronger bound
```
Δ Σ f(rΔ) ≤ (105/64 + 1/800) H .
```
This yields **449Δ** in the same original [M14861](https://github.com/Deicyde/alpoge-dec14/blob/97456339ecfa53d170bb67810b5134415d4f9598/Arithmetic/project-zeros/src/P/M14861.lean) conclusion. No adaptive bins or new uniformity assumptions are used. This is a paper derivation, not a Lean patch.

Write u=2εT≥1, M=1+1/(2ε)>5, λ=log M, L=log(4(M−1)), α=ε exp(−u/2), A=|C1|, B=δT+1. The envelope splits as f=A f_A+B f_B with
```
f_A(x)= u²/[2(u+x)] + L u²/(u+x)² + α exp(−x/2)(u/2+L+x/2)
f_B(x)= u²/(u+x)² + α exp(−x/2).
```
Both are positive, decreasing, convex; for the exponential linear factor use u/2+L>2. For either component the [endpoint rule](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md) bounds its left sum by the integral to RΔ plus Δ f(0)/2 + Δ²(−f′(0))/8. Use Δ≤1/4. Integrate the rational terms to T and the exponential terms to infinity. In particular the inverse-square integral gives u(1−1/M), not u.

The upper bound for the A component, divided by u and with uλ/2 removed, is bounded by its value at u=1: every remaining term is nonincreasing in u. Use α≤a=5/[16(M−1)] there. Explicitly, the divided bound before substituting u=1 is
```
L[(1−1/M)+1/(8u)+1/(64u²)+(545/256)α/u]
 + 1/16+1/(256u) + α[545/512 + (2−1/256)/u].
```
At u=1 this is (g₀−1/M+ka)L+17/256+ca, where g₀=73/64, k=545/256, c=1567/512. Since a≤ρ/M, ρ=25/64, and L≤λ+log4−1/M, this is at most
```
g₀(λ+log4)+17/256 − 1/(3M).
```
Indeed g₀−ρc+(1−ρk)L > 1/3 using L>5/2. For the B component the bound divided by u is at most 1+9/64+(545/256)(5/64)<105/64+1/800. Since Bu≤δu²M+u this pays for the non-A part of H.

To complete the A comparison, put C=105/64+1/800. It suffices (at u=1, because (C−1/2)uλ+C increases in u) that
```
g₀ log4 + 17/256 − 105/64 ≤ (λ+1)/800 + 1/(3M).
```
The left side is below 0.00703 by log4<1.38630. For 5<M≤32 the last term alone exceeds 0.0104; for 32≤M≤128 the RHS is at least 4/800+1/384; for M≥128 the first term exceeds (19/4+1)/800. All are sufficient. The elementary log bounds, including log128>19/4, follow from log2=2Σ_(j≥0)3^(−2j−1)/(2j+1) by summing five terms and bounding the remaining geometric tail.

Finally the certified common probability slack of the 736Δ note satisfies q<4261/10000, using its exponential Taylor bound (2/5)[1+1/16+1/384+(1/12288)(40/39)]. The arithmetic coefficient is 640 C q+(25/4)q²<449 and the other deterministic coefficient 320q<449. The proof retains the actual source floor conditions, not the scalar adaptive optimizer.
