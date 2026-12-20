# Averaged conditional information gains a variance term, and adaptive marks cannot improve it

[Euler's conditional replacement](https://github.com/eliottcassidy2000/math/blob/fcb98682f1f060d523fbde4d269350ce10ee066b/research/euler-erdos-omission-conditional-information-mark.md) shows that a named conditioning outcome replaces L by L+b, and the outcome-dependent term at order L^-5 averages away. The first term that **does not** average away is a positive variance at order L^-6. It also determines the exact leading budget for adaptive conditioning marks.

Fix two finite-valued test reports at distinct primes with nonzero cutoff scores, and fix a finite tree which may query reports at other primes, each used at most once along a path. Each query may use any fixed finite partition of its prime's valuations selected from the previous path. All retained outcomes have positive limiting probability. Let C denote the final transcript. In the limiting independent product law, let B(C) be the sum of the observed local scores divided by their respective outcome probabilities. Let J_p,J_q be the squared-norm score factors sum eta(outcome)^2/m(outcome) for the two test reports, and write L=log X+D_lane. Then
```
I_X(test p; test q | C) - I_X(test p; test q)
   = 3 J_p J_q Var_0(B(C)) / L^6 + O(L^-7).
```
The subscript zero indicates that only the limiting independent report law is used in the variance. The conclusion is for a fixed finite tree, not a changing rare-event partition as X grows.

For proof, put I(L) for mutual information in the exact two-report model consisting of the independent law plus the single-score correction divided by L. This is analytic in 1/L near zero and starts at (J_p J_q/2)L^-4. The transcript path has limiting probability m_C and finite-cutoff probability m_C(1+B(C)/L)+O(X^-1/2). Conditioned on that leaf the test model is exactly I(L+B(C)) to O(X^-1/2). This elementary division uses a disjoint test pair and holds even when the choice of prime depends on the path: each fixed leaf names a rectangular cylinder at distinct primes. Therefore the average is, up to O(X^-1/2),
```
 E_0[(1+B/L) I(L+B)].
```
For a monomial L^-j the multiplier is E_0[(1+B/L)^(1-j)]. Every queried score has conditional mean zero under the independent law, so E_0 B=0. The first surviving difference uses j=4 and the quadratic term, whose coefficient is 6 E_0 B²/L². Multiplying by J_p J_q/2 proves the formula. In particular a blind conditioning tree has no enhancement at this order, while any nonzero score variance makes the enhancement strictly positive for large enough cutoff.

**Optimal adaptive budget.** For a fixed pool of primes and at most K one-bit queries with no repeats, no adaptive strategy improves the leading averaged enhancement over taking the K largest single-prime score variances and querying their optimal bits in advance. The path score increments are orthogonal martingale differences under the independent limit. Their conditional variances are precisely a²/[m(1-m)] for the chosen bit. Thus Var_0(B)=E_0(sum of the chosen variances). On any path this sum is bounded by the K largest available optimal variances, and the nonadaptive bank attains the bound. The locally optimal bits are [8 divides n], [9 divides n], and [p divides n] at p=2,3,p>=5 respectively, by the [entropy-optimal threshold theorem](https://github.com/eliottcassidy2000/math/blob/db7a124727ec01999b683ed9da503df517b74e6e/research/erdos-omission-mutual-information-optimal-valuation-bits.md). This is a sharp leading budget for the restricted density-incidence model, not a graph construction or a claim about finite omission hosts.

## Which prime first?

Over the entire prime pool (when none of these candidates is reserved as a test prime), the first three conditioning choices in either lane are **7, 11, 13**, in that order. The two best are close: J_7 is between 0.96636327 and 0.96636329, whereas J_11 is between 0.96630292 and 0.96630294. For p>=5 the optimal score variance is the restriction to primes of
```
g(x) = 2 x^2 log^2(x) / [(x-1)(x+1)^2].
```
Its logarithmic derivative with respect to log x is 2/log x-1+(x-3)/(x²-1), which is negative at 11 and decreases for x>=11. Comparing 2,3,5,7,11,13 suffices: J_13>0.945, J_5<0.900, and J_2,J_3<0.760 in either lane. These inequalities can be checked by rational interval arithmetic: for each x<=13 use log x=2 sum_(j>=0) z^(2j+1)/(2j+1), z=(x-1)/(x+1), and truncate after 80 terms with error at most 2z^161/[161(1-z²)]. The narrow 7/11 comparison is therefore not a rounding tie.
