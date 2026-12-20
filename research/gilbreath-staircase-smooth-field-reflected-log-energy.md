# Smooth staircase reads see a reflected logarithmic field

[Euler's hierarchical endpoint law](https://github.com/eliottcassidy2000/math/blob/2afbbe53c8ec9dfdd68ce17059cdf444ea776178/research/euler-staircase-overlapping-windows-hierarchical-endpoint-field.md) uses log-scale normalization for sharp windows. Smoothing a window removes that divergent term, and the remaining covariance is exactly a reflected logarithmic energy in the coordinate z=√(1−x²).

For real smooth f,g supported compactly inside (0,1), consider the centered smooth counts
`S_m(f)=sum_i f(i/m)(X_i−1/2)`
on the fair binomial-time geodesic. Put h(z)=f(√(1−z²)), k(z)=g(√(1−z²)), and extend both by zero to z>0 outside their support. Then
```
lim Cov(S_m(f),S_m(g))
 = 1/(2π²) ∫∫ h'(z) k'(w) log((z+w)/|z−w|) dz dw
 = 1/π² ∫_0^∞ s (∫ h(z) cos(sz) dz)(∫ k(w) cos(sw) dw) ds .
```
This is a finite covariance limit without dividing by log m. In particular its variance is strictly positive for any nonzero f, by uniqueness of the cosine transform. No Gaussian limit for these smooth counts is claimed here: their variances do not diverge, so the growing-variance cumulant estimate does not imply one.

## Cancel the shared anchor before taking the limit

Anchor the centered count C_m(x) to a site below both supports and still in the compact bulk. Partial summation in integral form gives `S_m(f)=−∫ f'(x) C_m(x) dx`. With V_m(x,y) the variance of the contiguous window between x and y (rounding to lattice sites), polarization gives
`Cov(C_m(x),C_m(y))=[V_m(anchor,x)+V_m(anchor,y)−V_m(x,y)]/2`.
The first two terms make zero contribution to smooth covariance because each derivative integrates to zero. Thus only `−(1/2) ∫∫ f'(x)g'(y)V_m(x,y) dxdy` remains.

From the [closed macroscopic endpoint formula](https://github.com/eliottcassidy2000/math/blob/1b768e48f487ba1c0222849d6a95f9f65177edfc/research/euler-staircase-macroscopic-variance-closed-endpoint-form.md), for fixed distinct x,y, the limit of `π² V_m(x,y)−log m` is
```
log|x−y| + F(x,y) − (F(x,x)+F(y,y))/2 + γ + log 2 + 1,
F(x,y)=log[(x+y)/(z(x)+z(y))²].
```
The constants and the two single-endpoint terms integrate to zero. Dominated convergence is permitted even near the diagonal: the [uniform bulk variance estimate](https://github.com/eliottcassidy2000/math/blob/9cb5f6e994e33a7eaa5e9ed34f3d1327c8e778bf/research/gilbreath-staircase-sine-variance-macroscopic-correction.md) bounds the centered expression by C+|log|x−y|| off the diagonal. One uses `1+ℓ` with the rounded lattice length ℓ, comparable to `1+m|x−y|`. The surviving off-diagonal primitive is `log|x−y|+F(x,y)=log(|z(x)−z(y)|/(z(x)+z(y)))`. Transform both integrals to z-coordinates; the two reversed orientations cancel. This gives the first formula.

For the second, insert an exponential regulator in the elementary identity
```
log((z+w)/|z−w|)=2∫_0^∞ sin(sz) sin(sw) ds/s.
```
Indeed the regulated right-hand side is one-half the log of the ratio `[(z+w)²+ε²]/[(z−w)²+ε²]`, so it converges in the double integral by integrability of the log singularity. Integrate the sine transforms of h' and k' by parts (no boundary terms), then remove the regulator by rapid decay. This gives the cosine energy. The [marked atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) distinction here is between endpoint marks with divergent point variance and smooth tabulations that cancel those point costs but preserve a reflected interaction. These are geodesic statistics, not prime adjacency.
