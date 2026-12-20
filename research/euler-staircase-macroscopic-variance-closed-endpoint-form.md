# The macroscopic staircase variance correction is a closed endpoint expression

The [macroscopic correction integral](https://github.com/eliottcassidy2000/math/blob/9cb5f6e994e33a7eaa5e9ed34f3d1327c8e778bf/research/gilbreath-staircase-sine-variance-macroscopic-correction.md) has an explicit primitive. Set z(x)=sqrt(1−x²) and
```
F(x,y)=log[(x+y)/(z(x)+z(y))²],  0<x,y<1.
```
For the compact bulk interval with endpoints asymptotic to am and bm, 0<a<b<1, the correction to the discrete sine variance is
```
[F(a,b)−(F(a,a)+F(b,b))/2]/π²
 = (1/π²) log[(a+b)/(2√(ab)) · 4z(a)z(b)/(z(a)+z(b))²].
```
Add this to (log ℓ+γ+log 2+1)/π², with an o(1) remainder.

To see this, use the symmetric kernel factor Hbar of the source. For x<y set z=z(x), w=z(y). Direct algebra gives
```
Hbar(x,y)/(y−x)²
 = z′(x)z′(y) [1/(z−w)² + 1/(z+w)²]
 = ∂x∂y log[(z−w)/(z+w)].
```
The sine reference 1/(y−x)² is ∂x∂y log(y−x). Subtract and use z−w=(y−x)(x+y)/(z+w) to get ∂x∂y F. The integrand is symmetric and regular, so integrate on the square and halve. The sign of the variance correction includes the minus sign in the source.

The two factors in the endpoint correction pull in opposite directions: separation in x increases the first factor above one, whereas separation in z reduces the second factor below one. The same primitive also gives the covariance between separated macroscopic intervals [a,b] and [c,d] with b<c. Set G(x,y)=log[(z(x)−z(y))/(z(x)+z(y))]. The limit is
```
−[G(b,d)−G(a,d)−G(b,c)+G(a,c)]/(2π²).
```
For the latter formula the [bulk kernel asymptotics](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md) are uniform away from the diagonal. The two opposite-parity orientations each occupy one quarter of the pairs, leaving Hbar/2. Ordinary rectangular integration gives the four endpoint terms. This is an abstract uniform-geodesic clock, not a prime-run result.