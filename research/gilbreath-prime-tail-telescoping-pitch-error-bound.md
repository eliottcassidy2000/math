# A telescoping pitch budget for nearly periodic prime tails

For increasing distinct primes p_0,…,p_(L−1), let Δ be their span, r<L a lag, D a proposed positive pitch and E the number of failed lag identities. The [robust wheel lemma](https://github.com/eliottcassidy2000/math/blob/355a1b53758a33966ef4ddcbcf739dd1bbe19aaa3b4/research/gilbreath-periodic-prime-tail-exact-cyclic-gap-budget.md#robust-form-the-number-of-forced-pitch-errors) gives E+r≥ceil((L−1)/(q−1)) for the least prime q not dividing D. The improvement is to charge every successful pitch to the span, not just to bound D≤Δ.

Put U_r equal to the sum of the last r primes less the sum of the first r primes. Then
```
(L−r−E)D + max(E,2E−1) ≤ U_r ≤ rΔ.
```
Indeed the sum of all lag differences telescopes to U_r. Each successful difference is D and each failed one is at least two except the at most one whose first prime is 2. The upper bound follows by pairing the first and last r sites, even if their index sets overlap. This includes a genuine prefix starting at 2.

Consequently a proposed error budget e<L−r is impossible whenever
```
(L−r−e) · prod_(p ≤ ceil((L−1)/(e+r))) p > U_r.
```
If E≤e the wheel forces q−1≥ceil((L−1)/(e+r)), and D must be divisible by all primes below q; at least L−r−e matching pitches would already overspend the span. The weighted accounting is the [prime-ending circulation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/prime-ending-circulation/README.md) distinction: spend a distance once per matching edge, not once per proposed pitch.

For the asymptotic consequence, suppose r=o(L). The case E>(L−r)/2 is already strong; otherwise D≤(2+o(1))rΔ/L. The prime number theorem bounds the first missed prime by (1+o(1)) log(2rΔ/L) if this logarithm grows, and by a constant otherwise. If r=o(L/log(2rΔ/L)), this gives, uniformly in D,
```
E ≥ (1−o(1)) L/log(2rΔ/L)
```
when the logarithm grows. At fixed lag and span O(L log L), at least (1−o(1))L/log log L lag identities fail. At fixed lag and polynomial span ≤L^C with C>1, the coefficient of L/log L improves from 1/C to 1/(C−1). For r=L^(α+o(1)), α<1, the corresponding coefficient is 1/(C−1+α) when its denominator is positive. These bounds constrain approximate periodicity, not general aperiodic collars.

One altered single gap can spoil at most r lag windows, so at least E/r single-gap edits are necessary to turn a period-r template into the prime window. This complements [Hardy's edited block-start bound](https://github.com/eliottcassidy2000/math/blob/42043c41cbb57396a8a97117ca56e8f5c78e93ca/research/hardy-gilbreath-edited-periodic-prime-tail-primorial-budget.md), and makes no claim about the anchored Gilbreath boundary.