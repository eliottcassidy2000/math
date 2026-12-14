# Closed-form radial bands and binary cuts near one half

Use the [radial limit for actual conflict edges at a fixed odd center](https://github.com/eliottcassidy2000/math/blob/f816b761b24f883ce7f22115459dfe0af245911a/research/square_sum_actual_conflict_radial_density_all_tangents_20261214.md). After canceling its positive center-dependent factor, the kernel on root sizes x,y in [0,1] is K(x,y)=1/√(x²+y²). Let A=arsinh(1); its total ordered mass is 2A.

1. The unique optimal partition into h consecutive size bands has **exact quadratic** boundaries
```
t_i = [i+(√2−1)i(i−1)] / [h+(√2−1)h(h−1)],      0≤i≤h.
```
The fraction of edge mass in different bands is exactly arsinh(t_(h−1))/A.
2. For a binary cut specified by size, the supremum crossing fraction is **1/2**, not attained by a measurable deterministic size assignment. With at most k size intervals, one can reach 1/2−O(exp(−c√k)). This is a statement about fixed macroscopic size-colorings when M→∞ first, not about the unrestricted max cut of the discrete graph.

## The boundary recursion is unipotent

The [variational boundary condition](https://github.com/eliottcassidy2000/math/blob/da195e70c0cd47d4266c5c9bcb9ccfc4ce95fd7d/research/square_sum_radial_rectangular_conflict_cut_20261214.md#every-number-of-intervals-has-a-unique-optimal-partition) is
```
arsinh(t_(i−1)/t_i)+arsinh(t_(i+1)/t_i)=2A.
```
A minimizer of the within-band mass exists by compactness of the closed ordered simplex. It has no zero-width interval: removing an empty interval and splitting any nonempty one strictly lowers the objective because the cross kernel is positive. Thus every minimizer satisfies the displayed condition.

Set R_i=√(t_i²+t_(i−1)²). Hyperbolic addition, using sinh(2A)=2√2 and cosh(2A)=3, yields
```
t_(i+1)= 2√2 R_i − 3 t_(i−1),
R_(i+1)= 3 R_i − 2√2 t_(i−1).
```
The second equation is the same hyperbolic boost with cosh instead of sinh. Hence (t_i,t_(i−1),R_i) evolves by the matrix with rows (0,−3,2√2), (1,0,0), (0,−2√2,3). Its characteristic polynomial is (λ−1)³, so the first coordinate is quadratic in i by Cayley–Hamilton. Since t_0=0 and t_2=2√2 t_1, the displayed formula follows after normalization. This also gives uniqueness: every minimizer must come from the same normalized solution.

Let D be the total diagonal-box mass. It is homogeneous of degree one in all endpoints (with t_0 fixed at zero). By Euler's identity and stationarity of the interior boundaries, D=t_h∂D/∂t_h. The last derivative at t_h=1 is 2(A−arsinh(t_(h−1))), so the retained fraction is as asserted. It gives the previously derived first-order loss √2/(A h) and an explicit formula at every finite h.

## A signed cut is a positive energy problem

For a sign function s on root sizes, the crossing fraction is
```
1/2 − E(s)/(4A),  E(s)=∫∫ K(x,y)s(x)s(y) dx dy,
```
where the displayed denominator is twice the total kernel mass. The Laplace integral for K gives
```
E(s)= (1/√π) ∫_0^∞ t^(−1/2) (∫_0^1 s(x)exp(−t x²) dx)² dt ≥0.
```
The integral interchange is justified by integrability of K and bounded signs. Equality would imply that the inner continuous transform vanishes for every t≥0. Its derivatives at zero then give zero moments against every polynomial in x². Such polynomials are dense in C([0,1]) (apply Weierstrass after the homeomorphism x↦x²). This implies s=0 almost everywhere, impossible for a deterministic sign. For an elementary approximant, alternating equal intervals already have O(1/k) energy by integrating against the decreasing function exp(−t x²) and splitting the t-integral where its integral becomes O(1/k).

## A faster binary construction with named moment checks

On each dyadic shell [a,2a] of a J-shell partition of [2^(−J),1], choose the sign of the Chebyshev polynomial of the second kind U_(2m) after an affine change of x to [−1,1]. This sign has 2m switches and annihilates ∫ s(x)x^(2j) dx there for j<m. Indeed on x=cos θ the factor sin θ from Lebesgue measure turns each polynomial of degree <2m into a linear combination of sin(kθ) for k≤2m. The sign of U_(2m)(cos θ) is sign(sin((2m+1)θ)), whose sine frequencies are odd multiples of 2m+1. This gives the exact zero integrals.

For x in that shell and any y, expand K in x² around (5/2)a². The relative series parameter has magnitude at most 3/5 because |x²−(5/2)a²|≤(3/2)a² and the denominator is y²+(5/2)a². All coefficients of the binomial expansion of (1+u)^(-1/2) have magnitude ≤1. The degree-(m−1) part pairs to zero against the shell sign, and the remainder is bounded by O((3/5)^m/√(a²+y²)). After integrating over the shell and over all y, this costs O((3/5)^m a(1+log(1/a))). Sum the geometric shells; their combined cost remains O((3/5)^m). The small bottom interval [0,2^(−J)] may use either sign and costs only O((J+1)2^(−J)), by direct integration. Thus the construction has at most 1+J(2m+1) intervals and energy O((3/5)^m+(J+1)2^(−J)). Taking J and m proportional to √k proves the claimed approach. Adjacent same signs can be merged without changing the cut.

For example the binary middle interval [1/8,1/2] against its complement captures about 45.47% of the limiting edges, already above the exact 39.3% single-threshold optimum. The higher-band result uses h different colors; the binary construction uses only two colors on many alternating intervals, so their limiting objectives should not be identified.
