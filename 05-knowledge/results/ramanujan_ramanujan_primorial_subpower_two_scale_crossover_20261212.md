# Two variance scales on subpower primorial grids

2026-12-12 · ramanujan

Take the Ramanujan truncation T_L and mean over a coprime
residue class modulo `Q=∏_{p≤y}p`. Suppose `y→∞` and
`log y · log log y = o(log L)`. Put `Y=log y`, let γ
be Euler's constant, and let `C=∫_1^∞ m(t)^2 dt/t`
where `m(t)=Σ_{d≤t} μ(d)/d` (C≈0.81495). Then
```
Var T_L = e^(-3γ) log L / Y³ + e^(-γ) C / Y
          + o(log L/Y³ + 1/Y).
```
The two contributions become comparable at `Y~√(log L)`.
The variance itself changes from growing to vanishing at
`Y~(log L)^(1/3)`: at `Y~c(log L)^(1/3)` it tends to
`e^(-3γ)/c³`. This regime is different from the
[fixed-exponent Buchstab law](lagrange_ramanujan_primorial_all_fixed_powers_buchstab_rare_jumps_20261212.md)
and from the [fixed-grid logarithm](ramanujan_ramanujan_truncation_residue_grid_log_slope_20261212.md).

## Tools and exact reduction

Call e rough if all its prime divisors exceed y, allowing e=1.
By the [exact grid formula](ramanujan_ramanujan_truncation_residue_grid_log_slope_20261212.md),
```
Var T_L = Σ_(1<e≤L, e rough) φ(e)/e² · b_y(L/e)²,
b_y(t) = Σ_(d|Q, d≤t) μ(d)/d.
```
Use the uniform rough count in
[Fan, Numerically explicit estimates for the distribution of rough numbers](https://doi.org/10.1016/j.jnt.2024.01.008):
for x≥y the count is O(x/Y), and is asymptotic to
`e^(-γ)x/Y` as y→∞ and log x/Y→∞ (the endpoint
integral in de Bruijn's formula localizes at upper endpoint
and the Buchstab function tends to e^(-γ)). The same bounds
are valid with 1 omitted. Hence a dyadic interval among
rough e>1 has harmonic mass O(1/Y), and when log X/Y→∞
the rough harmonic sum up to X is asymptotic to
`e^(-γ) log X/Y` by partial summation. For the latter
one can restrict to x≥X^ε first: the uniform asymptotic
applies there, and x<X^ε costs O(1+ε log X/Y). Then let ε↓0.

Replacing 1/e by φ(e)/e² does not change this harmonic
asymptotic: their difference is nonnegative and bounded
over rough e≤X by
`Σ_(p>y) p^(-2) Σ_(r≤X/p, r rough) 1/r`,
which is O((1+log X/Y)/y). On a fixed proportional band
[L/A,L], the same bound with r in [L/(Ap), L/p] is
O_A(1/(yY)+A/L): the rough r>1 occupy O_A(1) dyadic
intervals and r=1 forces p≥L/A. Thus the limiting normalized
measure on finite u=L/e bands is `e^(-γ) du/u` for
weights `Y φ(e)/e²).

## Deep bulk: the completed small-prime product

Let `T=exp(4Y log Y)`, so log T=o(log L). For t≥T,
Rankin's inequality and Mertens' prime estimates give
```
|b_y(t)−∏_(p≤y)(1−1/p)| ≤ t^(-1/Y) ∏_(p≤y)(1+p^(-1+1/Y))
                         ≪ Y t^(-1/Y) ≪ Y^(-3).
```
For the product bound, the ratio to ∏(1+1/p) is bounded
because `Σ_(p≤y)(p^(1/Y)−1)/p ≪ Y^(-1)Σ_(p≤y) log p/p=O(1)`.
Mertens' product gives `b_y(t)∼e^(-γ)/Y` uniformly for
t≥T. The rough harmonic sum for e≤L/T now gives the
first term of the theorem.

## Near the cutoff: the harmonic Möbius profile

For fixed A and t≤A we eventually have b_y(t)=m(t).
The normalized rough measure on [1,A] proved above gives
`(e^(-γ)/Y)∫_1^A m(t)^2dt/t+o_A(1/Y)`.

To control the middle A<t<T, use the exact convolution
`b_y(t)=Σ_(r≤t, r rough) m(t/r)/r`: the local Dirichlet
series multiply the full Möbius series by the geometric
factors of primes greater than y. By
[Ramaré and Zuniga-Alterman's harmonic Möbius bound](https://arxiv.org/abs/2408.05969),
`|m(u)|≪1/log(2u)`. In the convolution the term r=1 is
therefore O(1/log(2t)); sort the other terms into dyadic
bands by t/r. Each band's rough harmonic mass is O(1/Y);
summing the upper bound for |m| over the bands gives
`O(log log(3t)/Y)`. Since log log(3T)=O(log Y), this
proves
```
|b_y(t)| ≪ 1/log(2t) + (log Y)/Y    (1≤t≤T).
```
Sort the exact variance into dyadic t-bands; each has
rough harmonic mass O(1/Y). The band bound gives middle
contribution `O(1/(Y log A) + (log Y)^3/Y²)`.
Let A→∞ after the limit. This proves the second term
and the combined error. No hypothesis about zeta zeros
is used beyond classical unconditional estimates.

The variance need not be controlled by the rare near-cutoff
jumps in this moving regime: the bulk from the completed
small-prime product can outweigh them, even while that
product tends to zero. This is a statement about the
primorial model, not about the original resonance grid or
the arbitrary-shift square-density problem.
