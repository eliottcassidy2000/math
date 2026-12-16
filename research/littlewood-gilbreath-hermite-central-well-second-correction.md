# The second Hermite correction at the central bias well

For the [clean-tail Hermite scale](https://github.com/eliottcassidy2000/math/blob/dd740ac3eaed3480cc460673b9be910957a90ad8/research/gilbreath-clean-tail-hermite-root-splitting-and-bias-scale.md), the first skew correction vanishes in the critical value when the number of sites is 2 modulo 4. The next term is not zero. For fixed degree m=6,10,14,... and a clean prime tail above Y, the maximum tolerated all-clear mass is
```
b_m S_2^(m/2) [1 − (m(m−2)/18) (log Y)/Y + o((log Y)/Y)],
b_m = m!/(2^(m/2) (m/2)!).
```
Here S_k is the sum of (p−L)^−k over p>Y and L is fixed. In degree six the correction is −(4/3)(log Y)/Y relative to the exact leading factor 15 S_2^3. Using the exact S_2 in the prefactor is important: replacing it by its first asymptotic incurs larger relative errors. Equality at the exact bias threshold still does not factor at finite cutoff.

## Expansion with the affine-coordinate term retained

Put e=sqrt(S_2), eta=S_3/(3e³), theta=S_4/(4e⁴), and write H=He_m for the monic probabilists' Hermite polynomial. In the scaled coordinate x=−1+e t, the normalized all-live polynomial divided by e^m is
```
H + eta H''' + e [t H''−H'''/2] − theta H'''' + eta² H''''''/2 + o(eta²).
```
The error is coefficientwise for fixed m. The e-term is larger than eta² for prime tails, so it cannot just be omitted in a general well calculation. It vanishes at the center of an even Hermite polynomial.

Indeed Euler's diagonal operator D=x d/dx gives log multiplier −sum_(k≥2) S_k(D^k−D)/k. In scaled coordinates the quadratic part is exactly −(1−e t)² ∂²/2. Write L=−∂²/2; its e-linear term is t∂². The cubic and quartic leading pieces are eta∂³ and −theta∂⁴. Their corrections are O(e eta+e theta), and terms of order at least five have operator norm O((max_p(1/(p−L))/e)^3). By [the prime number theorem](https://dlmf.nist.gov/27.12) and partial summation S_k~Y^(1−k)/((k−1)log Y), so all those remainders, e², and mixed e eta terms are o(eta²).

The constant-coefficient operators commute. For the first-order response to t∂², conjugate inside the exponential derivative: exp(−sL) t exp(sL)=t+s∂. Integrating 0<=s<=1 and then applying exp(L) gives the displayed e-term. The second-order skew term is eta² H^(6)/2.

## The moving minimum

For m=2 modulo 4 the central Hermite well is the unique shallowest negative one by the [extremum height law](https://github.com/eliottcassidy2000/math/blob/dd740ac3eaed3480cc460673b9be910957a90ad8/research/gilbreath-clean-tail-hermite-root-splitting-and-bias-scale.md). Its perturbed location is
```
t_* = (m−2) eta + o(eta).
```
From the [Hermite equation](https://dlmf.nist.gov/18.8) and H(0)=−b_m,
```
H''(0)=m b_m,
H''''(0)=−m(m−2)b_m,
H''''''(0)=m(m−2)(m−4)b_m.
```
Evaluating at the moving minimum adds −eta² H''''(0)²/(2H''(0)) to the critical value. Combining it with the direct fourth- and sixth-derivative terms gives
```
critical value = −b_m + m(m−2)b_m (theta−eta²) + o(eta²).
```
In particular, evaluating at the old center would give the wrong eta² coefficient. Now theta−eta²~(log Y)/(18Y). The tolerated mass equals the actual unscaled well depth divided by one plus that depth, by the [strict root boundary](https://github.com/eliottcassidy2000/math/blob/f7294105b7101d6fd5784d08f4a26fa304efd9c1/research/gilbreath-normalized-clean-tail-exact-root-repair-boundary.md); this conversion changes the relative result only by o(eta²).

The quadratic m=2 has a separate finer law. Its tolerated mass is exactly 1−K_2. Expanding K_2=prod_(p>Y)[1−(p−L−1)^−2] gives S_2+2S_3+O(S_4+S_2²), or S_2[1+1/Y+o(1/Y)]. Hence the m>=6 central wells become *less* tolerant than the Hermite leading scale, while m=2 becomes *more* tolerant at its smaller next scale. This is a count-factorization threshold for a CRT model, not an endpoint primality estimate.
