# The macroscopic smooth staircase field is Gaussian

The [reflected logarithmic covariance](https://github.com/eliottcassidy2000/math/blob/d8e26c931ecb94fbc6eda5a0c47294eba17b251f/research/gilbreath-staircase-smooth-field-reflected-log-energy.md) is the covariance of a **joint Gaussian limit** for any finite family of fixed real smooth compact-bulk tests at fair binomial time. The proof transfers a fixed-size spin-character cumulant bound to the randomized clock, then uses a Cauchy-kernel variance estimate to pass from odd polynomials to smooth reads. Together with the [moving-endpoint separation](https://github.com/eliottcassidy2000/math/blob/30718e78b749cd12c2539c358b9d19ab46b1f809/research/euler-staircase-moving-endpoints-smooth-independence.md), this identifies the smooth limit and its independence from the normalized sharp field.

## Fixed-rank polynomial tests

Write N=m(m+1)/2 and let D be the independent Bin(N,1/2) clock. The [shifted staircase correspondence](https://github.com/eliottcassidy2000/math/blob/d14e45da745e87322391d745354f4b0baf2dfce7/research/gauss-opposite-star-geodesics-shifted-staircase.md) identifies the path with a uniform shifted standard tableau. Conditioned on D=d, the strict partition of occupied lengths is the shape at rank d.

Use two results of [Matsumoto and Śniady, Random strict partitions and random shifted tableaux](https://doi.org/10.1007/s00029-020-0535-2): Proposition 6.1 identifies the rank-d shape law with the spin representation of the full staircase restricted to size d; Proposition 6.2, Section 6.3.6 and Theorem 5.1(d) give approximate factorization and the bound on cumulants of filtered observables. These bounds are uniform for d/N in a fixed compact subinterval of (0,1): normalized characters of any fixed cycle type on the restricted representation equal those on the full representation, and the scale in the estimates changes only by a bounded factor on such a band.

For odd j the power sum p_j=sum i^j X_i is in the spin algebra Γ and has filtration degree at most j+1. This last bound can be checked using [Matsumoto–Śniady, Linear versus spin, Proposition 7.4](https://doi.org/10.5802/alco.92): in each shifted multirectangular block its parts form a consecutive descending list of length p_l with top q_l, so summing their j-th powers is a polynomial of degree at most j+1 in p_l,q_l (by the elementary power-sum formula). Therefore for each fixed odd polynomial P the cumulants of order r≥2 of `Y_m(P)=sum P(i/m)X_i`, conditional on D=d, are O_P,r(m^(2−r)). For a mixed tuple of power sums the theorem uses exponent `(sum(j+1)−2(r−1))/2` in the size d, and dividing by the corresponding m^j gives exactly this bound.

It matters that the conditional mean μ_m and variance v_m of Y_m(P) are **polynomials in d/N of bounded degrees independent of m**. Indeed Y_m(P) and its square expand in finitely many normalized spin characters. Each conditional expectation of such a character with type π is a d-independent restricted character ratio times a constant and falling factorial (d)_{|π|}, by equation (36) of the source. For d<|π| this polynomial expression vanishes on the relevant integers.

## Put back the random clock

In any fixed central band, μ_m/m and v_m are bounded (the first trivially, the second by the cumulant bound). Since their degrees are fixed, their coefficients and derivatives are uniformly bounded on that band, by interpolation on a fixed number of grid points converging to distinct interior sites. Along any subsequence we can pass further so μ_m'/m at d/N=1/2 and v_m(1/2) converge. Taylor expansion then shows
```
μ_m(D/N)−E μ_m(D/N)
  = (μ_m'(1/2)/m) · m(D/N−1/2) + o_prob(1).
```
The remainder is O(m(D/N−1/2)^2) on the central band, and the binomial tails outside it are exponentially small; all conditional expectations at actual ranks are bounded by O(m). The binomial factor has a Gaussian limit. For the residual `Y_m(P)−μ_m(d/N)`, every deterministic sequence of ranks with d/N→1/2 has, on the further subsequence, the same Gaussian limit by the conditional cumulant bounds and convergence of its variance. It follows that the residual conditional characteristic functions converge uniformly on any shrinking binomial high-probability band: otherwise a sequence of ranks violating convergence would contradict the deterministic assertion. The residual thus converges jointly with the clock to an independent Gaussian. Every subsequence has a further Gaussian limit for the binomial-time centered polynomial read.

## A variance norm that controls approximation at the two physical ends

For any Lipschitz f on [0,1] with f(0)=0, the fair binomial-time law has the uniform estimate
```
Var(sum_i f(i/m) X_i) ≤ C Lip(f)^2.
```
To see this, split the determinantal variance into `tr(F²(K−K²))+(1/2)sum_(i,j)(f_i−f_j)² |K_ij|²`, with F=diag(f_i). For the first term use `f_i²≤Lip(f)² i/m`. The [Cauchy displacement](https://github.com/eliottcassidy2000/math/blob/9cde825c16d4182d52337f45c53a9645fee4ea71/research/gilbreath-cauchy-oscillator-sharp-parity-detection-scale.md) gives `tr(A(K−K²))=||w||²/2≤m/2`: the last inequality follows from `sum w_i²/i≤1` using the [active central-binomial formula](https://github.com/eliottcassidy2000/math/blob/53d3c2e93bca15bee3f5e5aae5a6ad0a01ce1d96/research/gilbreath-cauchy-fair-clock-exact-profile-and-information.md) and `sum_(s=0)^m c_s c_(m−s)=1`. For the second term the [cross Wronskian](https://github.com/eliottcassidy2000/math/blob/31e5e42042f797bd20766e728fba0c0f916b5434/research/gilbreath-cauchy-fair-cross-sheet-sine-kernel.md) cancels (i−j)^2, leaving the bound
```
Lip(f)^2/m² · sum_(i active, j inactive) 4 w_i² u_j²/(i+j)²
 ≤ Lip(f)^2/m² · (sum_i w_i²/i)(sum_j u_j²/j).
```
The latter sum is at most m²/4 by the [inactive profile](https://github.com/eliottcassidy2000/math/blob/f7729f1c2a7eeb440a46ddccdc441b4d066e38f5/research/gilbreath-cauchy-inactive-cubic-profile-and-information-growth.md) and the same convolution, now at m−1. This proves the uniform norm bound.

For smooth compact-bulk f, approximate its derivative uniformly on [0,1] by polynomials in x² (apply polynomial approximation to f'(√x)), then integrate from zero. The resulting P are odd polynomials and `Lip(f−P)` tends to zero. The bound above thus makes their **centered** statistics uniformly close in L². Centered polynomial and smooth tests also have uniformly bounded fourth moments under the binomial-time law: the [projection cumulant inequality](https://github.com/eliottcassidy2000/math/blob/cdd4c7a01e655ed37d7053cdee0fa51edf0b6adc/research/gilbreath-staircase-multiscale-gaussian-boundary-field.md) bounds order four by a constant times the variance and squared test sup norm. In particular the limiting variance of every polynomial Gaussian subsequence is its subsequential variance, and it differs from the smooth variance by an amount tending to zero with `Lip(f−P)`. Along any subsequence for the smooth statistic, approximate by these polynomial Gaussian sublimits, then send the approximation error to zero. Euler's finite reflected-log covariance (as computed in the linked smooth covariance proof) determines the unique Gaussian variance. Applying the argument to every linear combination proves joint convergence.

Unlike the sublinear sine transfer, this proof keeps the finite staircase boundary and the binomial clock contribution. It uses spin restriction for higher cumulants and the two-sheet Cauchy identity for approximation; neither input alone gives the full smooth law. This is the abstract uniform-geodesic experiment, not prime adjacency.
