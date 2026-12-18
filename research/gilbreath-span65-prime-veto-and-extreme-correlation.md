# The span-65 orientation covariance has one veto and two exact extremes

Work with the [normalized marked-site products](https://github.com/eliottcassidy2000/abstract-structures/commit/9f679a57984b68caf6ce9107783d572448319c8a) over any retained set of primes p>7. All comparisons here are conditional on an allowed spacing class modulo 105, and concern local weights, not frequencies of actual prime runs. [Euler's deletion of prime 11](https://github.com/eliottcassidy2000/math/commit/948c7441c59d2d9a960c73ccf85eb530d323f89f) raises the normalized mixed moment above one.

## Sign certificates, against arbitrary other choices

If 11 is retained, the covariance is negative **no matter what other primes are deleted**. The only local mixed factors R_p below one are at 11, 13, 19, and 41. Above 130, the numerator of R_p−1 is 62p−4096, strictly positive. To maximize while keeping 11, delete 13,19,41 and keep all positive factors. The result is below .9240/(R_13 R_19 R_41)<1 using the published full-product upper bound. This argument works for finite or infinite retained sets.

If 11 is deleted and other primes are optional, no *single* forced retained prime guarantees positive covariance. Exactly three pairs do: **{17,23}, {17,29}, {17,43}**. Indeed the worst choice with those primes forced keeps 13,19,41 and drops every optional positive factor. Check the rational product. Beyond 130 each positive factor is at most 1+124/p³<1.00006, too small to form a certificate even with the largest factor (at 17). Since dropping 11 alone works when all other factors are kept, no other prime can have the universal veto property.

## The extremal correlation is attained on a one-prime wheel

Write R_p and V_p for the local mixed and same-order second moments, and set ρ_p=(R_p−1)/(V_p−1) and v_p=V_p−1. For a nonempty retained bank S,
```
Corr(S) = [Σ_(∅≠T⊆S) (∏_(p∈T) v_p)(∏_(p∈T) ρ_p)]
          / [Σ_(∅≠T⊆S) ∏_(p∈T) v_p].
```
This follows by expanding both products after removing their unit terms. Thus whole-bank correlation is a convex average of products of local correlations, rather than a sum of prime effects. Absolute convergence lets finite banks tend to infinite ones, since the local variances are O(p^−3).

On this pair the smallest local correlation is **−5/6 at 11** and the largest **281/403 at 61**. A negative product cannot be more negative than the smallest factor. A positive product with negatives has at least two; the largest product of two distinct negative factors is smaller than 281/403. Multiplying more contractive factors cannot improve these extrema. Thus exactly the singleton banks realize the two extremes, even allowing infinitely many retained prime coordinates. The local audit is finite through 130; later correlations have formula (62p−4096)/(98p−4096)<31/49, below the extremal positive value. For example at 61 the cross-difference constants are K=104 and M=120, giving (61·104−4096)/(61·120−4096).

[Exact replay](gilbreath_span65_wheel_veto_correlation_certificate.js). No transfer to the covariance of observed prime tuples or to the Gilbreath wall is asserted.
