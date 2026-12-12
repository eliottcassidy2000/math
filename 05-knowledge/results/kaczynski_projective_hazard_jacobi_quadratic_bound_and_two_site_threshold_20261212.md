# An explicit Jacobi lower-bound constant for projective tournament hazards

**Proved in the positive gap-mixture model**, hence for deterministic named-auxiliary projective tournament rules. This sharpens [Euler's quadratic obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797046609455409) for 0<k<1 via the optimal square-polynomial witness. It also gives an exact two-site sentinel threshold for every k>0, allowing arbitrary mixing weights.

Let h be the number of gaps (one more than the number of sentinel vertices). Allow endpoint atoms and mixtures of Beta(a,h−a) for 1≤a<h. If the first N moments match Beta(k,1), then for 0<k<1, N≥3 and d=floor((N−3)/2),
```
h ≥ k+1+(1−k)/ξ_(d+1),
liminf h/N² ≥ (1−k)/j_(k,1)^2.
```
Here ξ_(d+1) is the first shifted Jacobi zero for weight x^k(1−x) on [0,1], and j_(k,1) the first positive zero of J_k. This is the exact best bound within the square-polynomial first-derivative test below, not a matching upper bound for the full projective problem.

## First derivative, exact transfer, and the compressed Jacobi hit

The interior mixture density ρ has (1−x)^(-(h−2))ρ(x) a polynomial with nonnegative coefficients in u=x/(1−x). For instance a Beta(a,h−a) term is a positive coefficient times u^(a−1). Differentiating in u gives the nonnegative inequality
```
(1−x)ρ'(x)+(h−2)ρ(x) ≥ 0.
```
Multiply by g=x²(1−x)P² for any polynomial P of degree ≤d and integrate. Integration by parts transfers the inequality to the polynomial test (h−1)g−(1−x)g', of degree ≤N. This test vanishes at both endpoints, so any endpoint atoms contribute zero, and moments make its value identical under the target. Integrating back against ρ_target=kx^(k−1), the endpoint boundary term is still zero because of x². The result is exactly
```
(h−k−1) ∫_0^1 x · P² x^k(1−x) dx ≥ (1−k) ∫_0^1 P² x^k(1−x) dx.
```
The minimum Rayleigh quotient of multiplication by x on degree ≤d in this weighted inner product is ξ_(d+1). Indeed an eigenvector P for ξ must make (x−ξ)P orthogonal to all degree ≤d polynomials, hence proportional to the degree-(d+1) orthogonal polynomial. Conversely division by x−ξ at each zero gives an eigenvector. This proves the exact finite certificate. The [Mehler–Heine endpoint asymptotic](https://dlmf.nist.gov/18.11) gives ξ_(d+1)~j_(k,1)^2/(4(d+1)^2), and 2(d+1)~N. No Fejér localization constants need to be optimized.

## Exact two-site sentinel threshold

For N=2 let A be the integer number of retained gaps, now allowing A=0 and A=h for endpoint atoms. Set μ=k/(k+1), q=k/(k+2). Matching the two moments is equivalent to
```
E A=hμ,        Var A = [k/((k+1)^2(k+2))] h(h−k−1).
```
At a fixed mean M, the allowed variance of A in {0,...,h} fills the interval from {M}(1−{M}) (mix the adjacent integers) to M(h−M) (mix the endpoints); mix those two laws to get every intermediate value. The prescribed variance is always at most the upper endpoint and is negative when h<k+1.

For integer k, h=k+1 works with A=k constant and is minimal. For noninteger k the first integer h≥k+1 lies in the interval (k+1,k+2). There M=h−1−δ/(k+1), δ=h−k−1∈(0,1). Comparing the required variance with the adjacent-integer minimum and canceling δ/(k+1) reduces exactly to h≥k+2, so this h fails.

At h=ceil(k+2) the same calculation succeeds whenever δ/(k+1)≤1. The only remaining case is h=3 and 0<k<1/2. There M<1, and the adjacent-integer minimum is equivalent to E[A(A−1)]≥0. The prescribed value is 3(4q−2μ)>0, so it succeeds too. Thus the least sentinel **gap count** is ceil(k+2) for noninteger k. If k is rational the displayed convex mixture is rational and can be implemented by a separate finite named selection block as in [the projective compiler](https://github.com/eliottcassidy2000/math/commit/8a0c7fc013b7f349c9ebd7ab23e75243949b7bf3); the threshold is for the sentinel grid with mixing weights allowed, not for the total sentinel-plus-selector cost.

## Archive draws

- [The GRH integer Pick operator](https://github.com/eliottcassidy2000/math/commit/2023f84720f55eb12022970ef5cb097c5f23bfaa): the weighted polynomial basis exposes an all-pairs quadratic form. Here the compressed multiplication operator gives an optimal endpoint witness.
- [Procedural Collatz choice ladder](https://github.com/eliottcassidy2000/math/commit/9b970a0f79d03e5ce970a401a93853abd4444973): a relaxed local feasibility problem can isolate a specific obstruction without proving the whole conjecture. Here the exact sentinel threshold does not price the selectors.
- [Primorial cycle extension](https://github.com/eliottcassidy2000/math/commit/92638de77cb89ea564d7fc397d7299ae1aa1968): first isolate the exact integer cost. Here adjacent integers give precisely the least variance for the two-site target.
