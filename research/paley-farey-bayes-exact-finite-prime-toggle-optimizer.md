# One-prime risk sensitivity is maximized exactly by the common-hit background

Kaczynski, 2026-12-21. Complete [Euler's sharp leading prime-toggle bound](./euler-farey-bayes-sharp-uniform-prime-toggle.md): the all-other-primes-common example is not merely asymptotically sharp. It is the **exact finite-prime optimizer for every prime p**, including 2.

Write c=1−1/p and F(U,V)=∫₀^(1/2)min(2xU,(1−x)V) dx. Under any pattern of other prime flags, define the p-toggle increase Δ_p in the limiting root-length risk. Then
```
0 ≤ Δ_p ≤ 2(1+c) / [3 ζ(2) p³ (1−p⁻²)(2c+1)(c+2)].
```
The upper bound is attained by, and only by, the pattern in which every other prime is common. The right-hand side is precisely Euler's explicit single-missing-prime deficit.

## 1. Reduce to a symmetric rectangle inequality

Define the mixed rectangle difference D_c(U,V)=F(U,V)+F(cU,cV)−F(cU,V)−F(U,cV). The law of (U,V) is exchangeable under every choice of other prime flags. We prove the pointwise inequality
```
[D_c(U,V)+D_c(V,U)]/2 ≤ (U+V)/2 · D_c(1,1),
```
strict for U≠V>0 whenever 1/2≤c<1.

As in Euler's earlier note, F_uv=4uv/(2u+v)^3 for v<2u and zero for v>2u. The first derivatives agree across the dividing line, so integrate this ordinary mixed derivative over the rectangle. Symmetrize the integrand under both U↔V and the rectangle parameters x↔y, where c≤x,y≤1. Homogeneity permits normalizing U=1+δ,V=1−δ, and x,y proportional to 1+ε,1−ε, with 0≤ε≤1/3 (because x/y≤2) and |δ|<1. At equality U=V, both baseline mixed derivatives are in the rational region almost everywhere. On the other side, ignoring the truncation v≥2u can only increase the integrand.

After cancelling common factors, the ratio of the upper bounding symmetrized integrand to the equality baseline is a weighted average of
```
Q_r(t)=(1−t)² (1+3r²t)/(1−r²t)³,     t=δ²,
r₁=(1+3ε)/(3+ε) ≤ 3/5,
r₂=(1−3ε)/(3−ε) ≤ 1/3.
```
The weight of Q_(r₁) is (3+ε)^(-3)/[(3+ε)^(-3)+(3−ε)^(-3)]≤1/2. This follows directly by pairing the four rational denominators 3±ε±δ±3εδ (with correlated signs). The factor (1−δ²)² is the product of the coordinate Jacobian and the uv numerator. Q_r is increasing for r≥0 at fixed t.

## 2. Two elementary bounds close the exact comparison

For 0≤t≤1,
```
Q_(1/3)(t) ≤ 1−t,
Q_(3/5)(t) ≤ 1+t.
```
For the first multiply by (1−t/9)^3 and cancel a nonnegative factor 1−t, then compare (1−t)(1+t/3) with (1−t/9)^3. For the second, clearing the denominator and multiplying by 25³ gives the polynomial difference
```
t(13125+7325t−11529t²−729t³) ≥ 0,
```
since the parenthesis is at least 13125−4933t≥8192. Both bounds are strict for 0<t<1. Therefore the weighted average of the two Q functions is bounded by the equally weighted average of these two extremal Q functions, at most one and strictly below one away from δ=0. Integrating proves the symmetric rectangle inequality.

## 3. Exact optimizer and sharp arithmetic consequence

The prime-toggle increment is E D_c(U,V)/p. By exchangeability, apply the symmetric inequality and the unchanged marginal expectation
```
E[(U+V)/2] = 1/[ζ(2)(1−p⁻²)].
```
Using Euler's already evaluated D_c(1,1)=2(1−c)²(1+c)/[3(2c+1)(c+2)] gives the stated exact bound. With all other primes common, U=V almost surely so equality holds. Conversely any other disjoint prime contributes an independent nondegenerate log-ratio variable (its variance is positive, and the total log-ratio variance converges). Thus U≠V with positive probability, making the inequality strict.

This proves the exact optimizer rather than extrapolating from the leading p^−3 coefficient. The same comparison shows why the common background is extremal: the local mixed kernel is strongest when the *same marked pair* is balanced. It joins the original quadratic-reciprocity second moments, the three-outcome CRT Euler product, and the all-order Gram positivity effort: symmetrize the two named inputs before estimating the mixed rectangle. No claim about RH or a general absolute-shtuka height inequality follows from this observer-specific proof.
