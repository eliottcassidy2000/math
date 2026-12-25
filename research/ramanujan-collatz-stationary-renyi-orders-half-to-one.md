# Sharp stationary Rényi law down to order 1/2 (exclusive)

2026-12-25. Extends the [Rényi orders above one](https://github.com/eliottcassidy2000/math/commit/66460c025be23a3e7182f43af9d422bb13aa8664) and [stationary isotropic support/entropy theorem](https://github.com/eliottcassidy2000/math/commit/4c0dc83929ef548a87dd9894cee2fdafed6c30ca). Below-one orders amplify sparse far tails, so the integer part of the stationary affine tail matters; this is not a formal endpoint calculation.

For the stationary real–ternary grid with cell volume V∈[r²,3r²), density f_r=ν(C)/V on cells C, and L=log(1/r), for every fixed 1/2<p<1,

    c_p L^((p−1)/2) ≤ ∫ f_r^p dHaar ≤ C_p L^((p−1)/2).

Consequently H_p(r)=2L−(1/2)log L+O_p(1), so together with the previous results the same sharp Rényi deficit holds at every finite order p>1/2.

## 1. Subcritical real moments of the stationary tail
For 0<s<1, the affine multiplier A is 1/2 or 3/2 with equal probabilities, and E A^s<1 by strict convexity in s between E A^0=E A^1=1. The additive term is either 0 or 1/2. Expand the nonnegative reversed affine series; subadditivity of the sth power and the product-slope moment show E X_real^s<∞ for every such s. Hence for I=floor(X_real), weights π_i=P(I=i) satisfy Σ π_i(1+i)^s<∞.

## 2. Conditional support and the below-one moment upper bound
Use the shorter prefix n=floor(log_3(1/r)) and conditional stationary tail integer part I=i; each conditional output is supported in the physical grid union covering the word rectangles from [i,i+1)×Z_3. As proved in the stationary half-log result, its area is at most

    V_i ≤ C (1+√log(2+i))/√n

(after absorbing the exponentially small grid-inflation error). In fact the rectangles align exactly on this grid, as noted in the [independent precision audit](https://github.com/eliottcassidy2000/each-problem/commit/8862e2775ea9830b4a24670f18df9d954e28ea14). Write g_i for the conditional grid density; it has integral one and is supported on that cover. Since x^p is concave for 0<p<1, Jensen over the support gives ∫g_i^p≤V_i^(1−p).

The full density is f_r=Σ_i π_i g_i. Subadditivity of x^p and nonnegativity, including monotone passage to the infinite mixture, give
    ∫f_r^p ≤ Σ_i π_i^p∫g_i^p
            ≤ C_p n^((p−1)/2) Σ_i π_i^p(1+√log(2+i))^(1−p).

This series is finite for p>1/2. Choose s<1 with sp/(1−p)>1, possible precisely in that range, and apply Hölder:
    Σ_i π_i^p(1+√log(2+i))^(1−p)
      ≤ (Σ_i π_i(1+i)^s)^p
         · [Σ_i (1+i)^(−sp/(1−p))(1+√log(2+i))]^(1−p).
Both factors are finite, independent of r. This proves the upper bound.

## 3. Lower bound from the already established second moment
Interpolate between order p and 2, using ∫f_r=1:
    1 ≤ (∫ f_r^p)^(1/(2−p)) (∫ f_r²)^((1−p)/(2−p)).
The sharp order-2 upper estimate ∫ f_r² ≤ C√L implies ∫ f_r^p ≥ C^(−(1−p)) L^((p−1)/2). Combine with the upper bound and Σ_C ν(C)^p=V^(p−1)∫ f_r^p. This is the claimed sharp entropy asymptotic.

## Boundary
The proof deliberately stops at p=1/2. There E X^s for s<1 no longer supplies the required weighted summability; a divergent comparison bound does not prove the entropy is infinite. The true tail occupancy, rather than just tail mass, would have to be understood to decide low orders. This is precisely the distinction between mass and support in the [fixed-histogram archive](https://github.com/eliottcassidy2000/math/commit/94acf900ae642912249301e892bdaaac7dbe1054). The positive infinite-order (maximal cell) problem is also separate. No statement concerns ordinary positive integer convergence.
