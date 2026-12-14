# The Grassmann circuit separates fixed counts but not the two-plane norm rank

Use the [m-return image circuit](https://github.com/eliottcassidy2000/math/blob/74363d69620ec79a5ca973ecf1416e19e6759154/research/ramanujan_grassmann_duality_arbitrary_arity_transvection_circuit_20261214.md) in dimension 2m. Let the full additive group G=F_q^m act by 1+Σa_i u_iφ_i, with all scalar weights in each return line. Work with permutation modules in characteristic p dividing q. The full-group norm Σ_(g∈G)g has rank equal to the number of free G-orbits, as in the [common-image modular rank read](https://github.com/eliottcassidy2000/math/blob/f92e8324881fae6f5b6e227d76c78d3f08d13f3e/research/grassmann_dual_common_image_modular_norm_rank_20261214.md): on an orbit the norm of a basis vector is the orbit sum multiplied by the stabilizer size. For q=p the full norm is the product of the m separate geometric sums of the marked generators.

**Result.** On Gr(2,V) and Gr(2m−2,V), the full norm ranks agree for every q, while the common fixed counts differ for m≥3. On points versus hyperplanes the ranks are 0 and (q−1)^(m−1)−(−1)^(m−1). Thus when q=2 and m is odd even the point/hyperplane full norm ranks both vanish, despite the fixed gap q^m.

## Free plane count

Write U=span(u_i) (dimension m−1) and K=∩ker φ_i (dimension m), with U⊂K. Let F=F_q^m be the image of the coordinate map φ; in the dual bank the projection image is the hyperplane E⊂F of coordinate sum zero after normalizing the circuit's coefficients. Write A_j(H) for the j-planes of a space H⊂F not contained in any coordinate hyperplane.

An element stabilizes W iff Σa_i · [u_i mod W] ⊗ [φ_i restricted to W] is zero, because its square-zero correction must map W into W. So the stabilizer is trivial iff these m tensors are independent.

- **Original bank, k=2.** If φ(W) has dimension ≤1 the tensors span at most m−1 dimensions. If φ(W) has dimension 2, W misses K and hence U. The images modulo W retain just their one circuit relation with all coefficients nonzero. When all φ_i|W are nonzero, the tensors are independent: any nonzero relation would require all its coefficients nonzero and would make all φ_i|W proportional, contradicting projection rank two. If any restricted covector is zero, freeness is impossible. The A₂(F) allowed projections each lift in q^(2m) ways, giving q^m A₂(F) free orbits.
- **Dual bank, k=2.** The image vectors are independent and the common kernel K' has dimension m+1; its image span U' has dimension m. For projection rank two the plane misses K', so freeness is exactly membership of its projection in A₂(E), giving q^(2m+2) free planes. For projection rank one, the kernel intersection is a line L. If L lies in U', the projected vectors are dependent and one-dimensional restricted covectors cannot produce m independent tensors. Otherwise they remain independent, and every full-support projection line in E admits q^m choices for L in K' outside U' and q^m graph lifts modulo L. So there are q^(2m)A₁(E) further free planes; projection rank zero contributes nothing. The total rank is q^m[q² A₂(E)+A₁(E)].

The ranks match because
```
A₂(F) = q² A₂(E)+A₁(E).
```
Apply coordinate-hyperplane inclusion–exclusion. When j coordinates are killed, F has dimension m−j and E has dimension m−j−1 if any coordinate remains. The Gaussian recursion G(a,2)=q²G(a−1,2)+G(a−1,1) proves the identity term by term. At a=0 every summand is zero.

## Point exception and finite tests

An original point cannot be free: its tensor read has rank at most m−1. For a dual point, freeness requires all m coordinate values to be nonzero, with their sum zero. There are ((q−1)^m+(−1)^m(q−1))/q such m-vectors by finite additive-character orthogonality. Each has q^(m+1) vector lifts; divide by q−1 for projectivization and then q^m for free orbits. This gives the claimed formula.

In F₂, direct rank checks for m=3,4,5 give equal two-plane ranks 32, 208, 1280 respectively, even as the common fixed counts differ (19/35, 67/155, 235/651). So the marked fixed read and the marked matrix-product norm rank are genuinely distinct even at full arity. No absolute shtuka construction is asserted.

## All precision layers for the same circuit

The preceding cancellation gives a short formula for the *difference* of the entire orbit-size census, so there is no need to enumerate intermediate stabilizers. Write G_j=(q^j−1)/(q−1), H_h=(q−1)^(h−1), E_h=[H_h−(−1)^(h−1)]/q, and s_h=min(h,m−1). Let D(X) be the difference of the element-count polynomials (original minus dual), where a plane in an orbit of size q^j contributes X^j. Then
```
D(X) = Gaus(m,2) − Gaus(m+1,2)
     + Σ_(h=1)^m binom(m,h) [
         q^(m−1) H_h (G_(s_h) X^(s_h−1)+(G_m−G_(s_h)) X^s_h)
       − q^m E_h (G_h X^(h−1)+(G_m−G_h) X^h) ].
```
Here Gaus denotes the Gaussian binomial, unlike G_j which counts lines. For each projection support of size h the projection-rank-two counts differ by exactly −q^(2m)E_h at orbit exponent h by the same Gaussian recursion. The dual rank-one cases with kernel line outside U' cancel precisely that term. The remaining original rank-one projection has H_h line choices; its kernel line inside the span of the h image vectors reduces rank by one, otherwise not. Those image vectors have rank s_h. There are q^(m−1) lifts per kernel line and projection. The remaining dual rank-one projection has E_h choices; the kernel line is within U', and reduces the h independent images exactly when in their span. Its lifts are q^m. Projection rank zero gives the displayed Gaussian difference.

The coefficient [X^j]D divided by q^j is the difference in number of orbits of exponent j. On each orbit the sole nonzero Smith entry of the norm is the stabilizer size q^(m−j). For q=p^f, therefore, multiply the orbit-count differences by max(0,a−f(m−j)) and sum to get the difference of logarithmic image sizes modulo p^a.

For m=3,q=2 the original orbit counts at sizes 1,2,4,8 are (19,60,64,32) and the dual ones are (35,36,72,32). The norm image logarithms agree at precision 1 (32 each), favor the larger plane chart at precision 2 (128 vs 136), then reverse at precision 3 (284 vs 276), remaining separated by eight at every later precision since both total orbit counts are 175. This is a different crossover from the [common-image case](https://github.com/eliottcassidy2000/math/blob/33792c5c47bfca2ea58bad9ce011a29cafde379d/research/grassmann_common_image_norm_prime_power_reversal_20261214.md): at the very first precision the circuit is invisible rather than favoring either side.
