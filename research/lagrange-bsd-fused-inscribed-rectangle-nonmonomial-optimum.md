# The fused BSD budget has the same nonmonomial obstruction

The [fused Chapter 15 test](https://github.com/eliottcassidy2000/math/blob/2b66dc007fa9de9fd2ad49c41087fe9c55ebfaca/research/gauss-bsd-finite-prime-height-kernel-frontier.md) replaces the rectangular forbidden region by A<xN and A+C<(x+y)N. The [global half-power argument](https://github.com/eliottcassidy2000/math/blob/d1033f0a18a30dde7e56a22a16f58d1a4445d0ab/research/lagrange-bsd-half-power-interpolation-global-bank-bound.md) works here by testing only an inscribed rectangle. This loses no leading cost at the optimum. More importantly, truncating that same rectangle at the available half-power degree rules out positive net credit below the degree bend, regardless of the coefficient lattice.

## Exact finite lower bound

Let q be prime, D=q+1, Φ the degree-D Frobenius form, and L a finite-index lattice in the degree-h binary forms over Z_q. Let K≥2, i=floor(K/2), j=ceil(K/2). Suppose every mixed K-fold product in L lies in
```
J=(q^X)+(q,Φ)^T
```
in degree Kh. For any positive integers A,B with
```
 A≤X,   A+B≤T+1,   D B≤ i h+1,
```
the lattice index in valuation digits satisfies
```
 length(H_h/L) ≥ D A B/(i²+j²).
```
Indeed any monomial of J lies outside the A by B rectangle, so J⊂(q^A,Φ^B), and one applies half-power interpolation and complementary-corner duality. No local wedge has to be Gorenstein; the inscribed rectangle is. The implicit q+1 independent jet strips are paired after taking half-powers, so degree h itself need not interpolate them. If only actual powers of every f in L are required, replace A in the bound by max(0,A−v_q(K!)); polarize *after* mapping to the rectangle. The optimal finite pair can be found by maximizing B·min(X,T+1−B) with 1≤B≤min(T,floor((ih+1)/D)); only the branch junction and the nearest integers to the quadratic vertex need checking.

## The manuscript regime y≥x, including the degree bend

Use power K≈ℓN/(2h) at block length ℓ and X≈xN, T≈(x+y)N. Let N tend to infinity for fixed h,ℓ,q. In the preceding bound take A/N→x and B/N→min(y,ℓ/(4D)). At an endpoint use an arbitrarily small interior margin to absorb rounding. Normalize the coefficient-index charge by 2h(h+1), as in the [height budget](https://github.com/eliottcassidy2000/math/blob/13d5d429835a9867a235168976968d35ccf42988/research/heraclitus-bsd-finite-degree-exact-profitable-prime-test.md), and drop the common log q. For mixed products the resulting lower bound is
```
 coefficient-height charge ≥ [h/(h+1)] (4 D x/ℓ²) min(y, ℓ/(4D)).
```
For actual powers, replace x on the right by max(0,x−ℓ/[2h(q−1)]), using v_q(K!)≤K/(q−1). At fixed q this costs O_{q,x,y,ℓ}(1/h); no asymptotic cancellation loss survives when h then grows. The mixed bound and its leading consequences require neither a fixed slope nor monomial inputs.

If ℓ≤4Dy, the lower bound in the large-h model is x/ℓ, more than the finite-place credit t x/ℓ for t<1. The same negative sign holds uniformly on the finitely many such integer block lengths for large h, even for actual powers. If ℓ≥4Dy, the lower bound is 4Dxy/ℓ². Thus the net credit cannot exceed the weighted simplex optimum t²x/(16Dy), attained by the known cut at relaxed block length ℓ=8Dy/t. For integer blocks maximize t x/ℓ−4Dxy/ℓ² over integer ℓ; the existing weighted cut attains the leading cost at those lengths above the bend. Large block lengths growing with h do not evade the asymptotic optimum: their credit alone tends to zero. This rules out beating the leading **net** optimum by a uniform nonmonomial lattice in the fused two-counter model; it does not identify the maximal-credit frontier after the bend, where the rectangular lower bound may be loose.

For y<x and enough half-power degree the same idea takes A≈B≈(x+y)N/2. The inscribed square and the unit-slope simplex then match at leading area (x+y)²/2 when normalized in the power coordinates. No below-bend sign conclusion is claimed for that regime.

The archive connection is the [Ferrers opposite-corner duality](https://github.com/eliottcassidy2000/abstract-structures/blob/fe7d12ad48793cdec227b4427dcfc806339dbe66/abstract-concepts/ferrers-rectangle-duality-mixed-power-certificates.md): the same rectangle that measures determinant cost becomes an obstruction to gains from cancellation. The fused certificate is the formal ideal condition above, not every imaginable way of making the ordinary block vanish. The result does not exclude a single specially chosen form, a bigger ordinary kernel than this formal test detects, or a better transfer; it does not verify the BSD rank argument.
