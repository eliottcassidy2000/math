# A sharp shorter inverse for the reset-slope histogram

The [inverse-log expansion and inverse reading](https://github.com/eliottcassidy2000/math/blob/a5a75de1d8f5c02dff20dce533260197db0cb21d/research/gilbreath-finite-prefix-reset-all-log-orders-stieltjes.md) recovers the weighted moments of u=log t, where t is a projected reset slope. Normalize the **unweighted** residue-class histogram to total mass one. Then for a histogram with at most s slopes, **C and the coefficients through order 2s−2 suffice**, one fewer inverse-log term than the ordinary Vandermonde bound. This is sharp among normalized histograms, even with rational positive slopes and rational multiplicities. It does not recover the assignment of slopes to residue classes.

## Use the one normalization that survived reweighting

Write π for the normalized histogram of t>0 and ν for the measure which puts mass t times the original proportion at u=log t. The expansion recovers the moments Mⱼ=∫uʲ dν by a triangular transform, including M₀=C. In addition,
```
∫ exp(−u) dν(u) = 1.
```
Suppose two candidates have identical moments through 2s−2. Their difference is supported on distinct x₁<⋯<x_m with m≤2s. If m≤2s−1 then the ordinary Vandermonde system forces the difference to vanish. If m=2s, let P(z)=∏(z−xᵢ). The degree 0 through m−2 equations force the signed masses to be proportional to 1/P′(xᵢ), by polynomial interpolation. But their sum against e^(−xᵢ) is the (m−1)-st divided difference of e^(−x), which is nonzero since the corresponding derivative has constant nonzero sign. The remaining normalization kills that final direction.

## Sharpness and an explicit two-slope collision

For s≥2 take any 2s distinct ordered points and write [x₁,…,x_m]f for their divided difference of f=e^(−x). Set
```
ξ = [x₁,…,x_m](x f) / [x₁,…,x_m] f,
aᵢ = (xᵢ−ξ)/P′(xᵢ).
```
Then ∑aᵢ e^(−xᵢ)=0 and ∑aᵢ xᵢʲ=0 for j≤m−3: the latter is the leading coefficient of an interpolated polynomial of degree at most m−2. The divided-difference product rule gives ξ=x₁+[x₂,…,x_m]f/[x₁,…,x_m]f<x₁ by opposite derivative signs. Hence the aᵢ alternate in sign, exactly s of each. Split into positive and negative parts and scale both to make their e^(−x)-weighted mass one. These yield two different probability histograms invisible through inverse-log order 2s−3. To get rational slope and ordinary mass, use xᵢ=(i−1)log 2: the common log 2 factors cancel and the exponentials are rational powers of 2.

For s=2 a particularly small collision is:
```
histogram A: t=2 with weight 8/9, t=8 with weight 1/9
histogram B: t=1 with weight 4/9, t=4 with weight 5/9
M₀ = 24/9 for both;  M₁/(log 2) = 40/9 for both
M₂/(log 2)² = 88/9 versus 80/9.
```
Thus C and J need not separate even equal-cardinality residue histograms, whereas the next inverse-log coefficient does. These are abstract slope histograms; no periodic physical tape realizing the pair is asserted.

## A precision check for fixed finite slope alphabets

On a specified union of m≤2s marked log slopes xᵢ, let lᵢ be their Lagrange polynomials, Q the polynomial interpolating e^(−x), and q the leading coefficient of Q. Define
```
Lᵢ(x) = lᵢ(x) − Q(x)/(P′(xᵢ)q).
```
The degree is at most m−2. For two normalized candidates, the difference in weighted mass at xᵢ equals the integral of Lᵢ against their difference, because Q equals e^(−x) at every candidate node. Thus if each moment discrepancy up to m−2 is at most ε, the ordinary mass discrepancy at that point is at most e^(−xᵢ)·ε·||Lᵢ||₁, with the coefficient ℓ¹ norm. For a finite alphabet and known class count, a bound below one class's weight certifies equality. For reset slopes A/(kd), d≤D, distinct log slopes are separated by at least log(1+1/D); the delicate issue under noise is the resulting amplification, not an extra exact moment. This is precision **after** the triangular conversion from expansion coefficients.

The [marked integral lattice](https://github.com/eliottcassidy2000/math/commit/c32339b42f1c827212b5e5b6be84154a300d83fd) motivates keeping the stated mass normalization through the change of basis; [exact versus noisy trace](https://github.com/eliottcassidy2000/math/commit/b4eabcb81636b4a3ef35f1556ec076a2a61be1b1) separates uniqueness from read precision; and the [exact side-observer search](https://github.com/eliottcassidy2000/math/blob/a7bd7223546973abdbd718ac4308ab5942e45678/research/gilbreath_quadratic_apex_mixed_error_erasure_exact_budget_20261214.md) suggests constructing a genuine collision before claiming a read bound is sharp. This does not give prime-run bounds or identify any assigned residue class.

```js
const hist=[[[1,8],[3,1]],[[0,4],[2,5]]];const out=hist.map(H=>[0,1,2].map(j=>H.reduce((s,[k,a])=>s+a*2**k*k**j,0)));if(JSON.stringify(out)!=="[[24,40,88],[24,40,80]]")throw Error("collision");
```
