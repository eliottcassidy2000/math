# Exact Fourier denominator tails for the five-phase sieve forecasts

The [quadratic five-phase law](https://github.com/eliottcassidy2000/math/blob/fa50b80a208a840a1c7fa1a6e96ad93bedeeef68/research/narcissistic-quadratic-normalized-series-five-phase-covariance.md) and [parallel-twin counterpart](https://github.com/eliottcassidy2000/math/blob/0ca5ff801d1b5a4eb936326db0c02ff8a30708a3/research/littlewood-parallel-twin-covariance-five-phase-and-seven-residual.md) use the same local overlap weights 1,2,1. The phases depend on the model, and the available prime coordinates differ. Here we group the Fourier energy by the *whole reduced denominator*, not by a finite prime wheel. This is distinct from the [sliding variance and coboundary](https://github.com/eliottcassidy2000/math/blob/d04212fdaec2112f851c7c9bd3428817d0f518aa/research/weil-five-phase-sieve-sliding-variance-coboundary.md) and [bounded moment discrepancy](https://github.com/eliottcassidy2000/math/blob/7afbb1bc548b3703f8181a8a61d5e966805ab1ea/research/narcissistic-residual-covariance-period-free-bounded-moment-discrepancy.md).

Let S be the mean-one forecast on its CRT product with Haar measure, and S_≤Y its Fourier projection onto reduced denominators q≤Y. Then, with explicit positive constants below,
```
||S−S_≤Y||₂² ∼ K_quadratic (log Y)²/Y²     (quadratic digit test),
||S−S_≤Y||₂² ∼ K_twin      (log Y)⁵/Y²     (parallel twins).
```
The logarithm exponents are unchanged by deleting any fixed finite set of prime factors. The constants change. No prime tuple count appears in these equalities.

## Exact energy weights

For nontrivial local characters the Fourier coefficient is (2+2cos(2π k d_p/p))/(p−2)², with d_p nonzero. Parseval on the prime coordinate gives total nontrivial energy A_p=(6p−16)/(p−2)^4: summing the squared numerator over all k gives 6p (the cosine frequencies 1 and 2 do not alias), and the k=0 numerator square is 16. Therefore the total energy at a given reduced denominator q is ∏_(p|q)A_p if q is squarefree with all factors available, zero otherwise. The exact identity follows from the unique prime decomposition of a primitive character. In particular the full covariance Fourier coefficients are nonnegative, but positivity alone does not give the approximation error at denominator Y.

Put g(p)=p³A_p=6+O(1/p) for allowed primes, and extend multiplicatively on squarefree numbers, setting g=0 elsewhere. Parseval reduces the squared error to Σ_(q>Y)g(q)/q³. In the quadratic case the available primes are the class 1 mod 4. With χ=χ_4, its Dirichlet series is ζ(s)^3 L(s,χ)^3 E(s), where
```
E(s) = product_p (1+g(p)p^(−s)) (1−p^(−s))³ (1−χ(p)p^(−s))³.
```
At large split primes the linear correction is (g(p)−6)p^(−s). At inert primes there is no linear term. The Dirichlet series for E converges absolutely in every half-plane Re(s)>1/2, as follows by expanding the local polynomials and summing O(p^(−σ−1)+p^(−2σ)). Its value at 1 is strictly positive. The factors accounting for the excluded primes, if any, are simply included as written with g(p)=0.

For completeness, let h be the coefficient sequence of L(s,χ)^3 E(s). The partial sums of χ(n)d_3(n) are O(x^(2/3)): cover a triple product ≤x by the union of the events that a coordinate is ≤x^(1/3), use inclusion-exclusion, and in the single-small-coordinate terms apply the pair hyperbola bound O(sqrt(x/a)) from bounded sums of χ. Two small coordinates give O(x^(2/3)), and all three small gives a bounded product of three character sums. Convolution with the absolutely convergent E-coefficients preserves O(x^(2/3)). Also Σ_(n≤x)|h(n)|=O(x log²(2x)), by domination by d_3 times the absolute E-coefficients. The Dirichlet hyperbola method on g=d_3*h now gives
```
sum_(q≤x) g(q) = (L(1,χ)^3 E(1)/2) x (log x)² + O(x log x).
```
In detail, split at sqrt(x). The d_3 summatory function is x times a quadratic polynomial in log x with leading coefficient 1/2 and error O(x^(2/3)log²(2x)): inclusion-exclusion on a coordinate ≤x^(1/3) gives this using the divisor-pair hyperbola formula and harmonic sums. The total error from using that polynomial on the short h-side is O(x^(5/6)log^4(2x)). The other side uses the x^(2/3) bound for the h-sums, and is O(x^(5/6)log²(2x)), including the shared rectangle. Partial summation of h against (log m)^j/m for j≤2 permits extending the short polynomial's coefficients to infinity, again at O(x^(5/6)log^O(1)(2x)). Its leading coefficient uses Σh(m)/m=L(1,χ)^3 E(1).

For parallel twins the allowed primes are all p≥5. The factorization is ζ(s)^6 E_6(s) with E_6 local factors (1+g(p)p^(−s))(1−p^(−s))^6. The same absolute convergence holds, and the divisor hyperbola estimate for the sixfold divisor function gives the leading summatory term (E_6(1)/120) x(log x)^5 after convolution. In both cases integrating the summatory function against q^−3 divides its leading coefficient by two in the tail. Thus K_quadratic=L(1,χ)^3 E(1)/4 and K_twin=E_6(1)/240.

## A sharper quadratic sliding bound

The split-prime condition also improves the [coboundary norm estimate](https://github.com/eliottcassidy2000/math/blob/d04212fdaec2112f851c7c9bd3428817d0f518aa/research/weil-five-phase-sieve-sliding-variance-coboundary.md) for the quadratic model. Use its Fourier construction with r=u/(u−1). Its bound for the rth-power coefficient sum is bounded by a constant times
```
ζ(r) product_(p≡1 mod 4) (1 + (4p/(p−2)²)^r).
```
Euler logarithms for ζ and the nonzero limit L(1,χ)=π/4 give Σ_(p≡1 mod4)p^−r=(1/2)log ζ(r)+O(1), uniformly near 1. The product is therefore O((r−1)^−3) rather than O((r−1)^−5), since 1+4^r/2=3+O(r−1). The same Hausdorff–Young argument gives ||G||_u=O(u³) and all quadratic sliding windows have Haar forecast-error tails O(exp(−c y^(1/3))), uniformly in length. No optimality or transfer of these tails to observed prime counts is asserted.
