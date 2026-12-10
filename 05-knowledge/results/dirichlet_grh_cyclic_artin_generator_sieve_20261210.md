# A polylogarithmic generator search under Dirichlet GRH

**CONDITIONAL on Dirichlet GRH** for the characters in the
abelian realization. This improves the dependence on the number
of prime divisors in the
[exact Fourier indicator bound](https://github.com/eliottcassidy2000/math/commit/74ee4b1ccd3ed43e4bb064bf6346a495479646c8)
when the cyclic order has many distinct prime factors. No GRH
proof or nonabelian Artin holomorphy is assumed.

Let K be a subfield of Q(ζ_q), let G be its Galois group over Q,
and let C be a cyclic subgroup of order n and index I.
Put h=ω(n) and Z=min(log(2n), (h+1)log(h+2)).
For any ε>0, every interval (x/2,x) contains a prime p not
dividing q whose Frobenius generates C once
```text
x ≫_ε I² Z^(4+ε) (log(2Z))² (log(2q))².
```
One may take the smaller of this threshold and the prior
I²·4^ω(n)·(log(2q))² threshold, with their corresponding
constants. For the sieve estimate the useful input is the
distribution of subgroup divisibility tests, not a character
analysis of the full generator indicator.

## 1. The same analytic error for every divisor subgroup

For d|n let C^d be the subgroup consisting of d-th powers in C.
It has index Id in G and indicator whose Fourier L¹ norm is
exactly 1: its Fourier coefficients are 1/(Id) on the annihilator,
zero elsewhere. With the fixed nonnegative smooth bump w on (1/2,1)
and c_w its positive integral, the
[smoothed explicit formula](https://github.com/eliottcassidy2000/math/commit/74ee4b1ccd3ed43e4bb064bf6346a495479646c8)
therefore yields
```text
sum_(p∤q, Frob_p in C^d) (log p) w(p/x)
  = c_w x/(Id) + O_w(sqrt(x) log(2q)).
```
The same error applies to all d, with no conductor growth.
Passing from prime powers to primes costs O_w(sqrt(x)) by the
elementary Chebyshev bound on square roots and a trivial bound
on higher powers. Only characters of G are used.

## 2. Sieve small divisors, then remove large ones

Choose η in (0,1) with 2η<=ε, and let z=A_η Z, where A_η
will be a sufficiently large constant. Sieve only the primes
r<=z dividing n. With a generator c of C, a group element c^j
lies in C^d precisely when d divides j for every d|n, so this
is a dimension-one sieve with local density 1/r.
Take lower Rosser–Iwaniec weights λ_d for level D=z^(2+η),
supported on squarefree divisors d<=D of the product of the
sieving primes, with |λ_d|<=1. The
[linear sieve lower-weight theorem, Lemma 3.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/72EAECCAFD5999EB571250462322EF91/S144678871800023Xa.pdf/on_values_taken_by_the_largest_prime_factor_of_shifted_primes.pdf#page=5)
gives, uniformly for the subset of chosen primes,
```text
sum_d λ_d/d ≫_η product_(r|n, r≤z) (1−1/r) ≫_η 1/log(2z).
```
Here the usual dimension-one product upper bound in any
range follows from the full prime product by deletion, and
the lower sieve function is positive at 2+η. The constant
in z can also ensure the small-asymptotic-error requirement
for the weights. The second estimate uses the full Mertens
product as a lower bound.

The resulting lower test for passing the small primes is
sum_d λ_d 1_(C^d). Subtract 1_(C^r) for each r|n with r>z.
The difference is pointwise at most the generator indicator,
since each newly rejected element fails at least one of
those large primes, and the small-prime lower test never
exceeds one. The lost density is at most
```text
(1/I) sum_(r|n, r>z) 1/r ≤ (1/I) min(h/z, log(n)/(z log z)).
```
This is smaller than half the positive small-sieve density
with the stated choice of A_η. If the minimum defining Z uses
log(2n), take the second bound; otherwise h/z is smaller
than a sufficiently small constant times 1/log(2z). In the
latter case this follows uniformly since log(2z)/log(h+2)
is O(1+log A_η), and (1+log A_η)/A_η tends to zero. The total number of analytic
error terms is O(D+ω(n))=O_η(z^(2+η)), allowed even if n is
small (or treat bounded n with the exact indicator).

The smoothed prime sum of the lower test is therefore positive
when sqrt(x) exceeds a constant times
I z^(2+η) log(2z) log(2q). Squaring and using z as chosen gives
the assertion. The interval endpoints still come from support
of w. This uses only an aggregated existential generator test;
nothing here supplies the same bound for a specified generator.

## Quantitative scope

The saving comes from replacing an exact inclusion–exclusion
over all prime divisors by a lower test whose cost is controlled
by a power of log n. The exponent is not claimed optimal. The
same reasoning can use any smaller cutoff z whose sum of large
reciprocal prime divisors is below the lower-sieve main term.
For a prime-power n or very few distinct prime divisors, the
exact Fourier bound can be substantially sharper.
