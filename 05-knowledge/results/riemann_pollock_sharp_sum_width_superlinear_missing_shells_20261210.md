# A sharp sum interval and superlinear missing shells for Pollock norm–product fibers

Fix positive real P and write `m=P^(1/3)` and
`N=3m²+K`. For positive triples of product P and square
sum N, let S be the ordinary sum of the three legs. The
entire real range of S has an elementary, exact description.
As `K/m²→0`, its width is
```
K^(3/2)/(12√3 m²) · (1+O(K/m²)).
```
Each integral S gives at most one unordered positive integer
triple. In particular, for every fixed
`c<(12√3)^(2/3)`, the range `0≤K≤c m^(4/3)` admits
**no nontrivial integral norm–product collision** for
sufficiently large m. This is about equal product and norm,
not the first appearance of a single integral triple.

The same sum lattice also gives `Ω(m^(2/3))` locally
soluble but integrally empty square offsets at the
**superlinear scale** `K ≍ m^(4/3)`. They can be realized
as distinct, unmarked five-root moment fibers.

## 1. The two exact endpoints have two equal legs

For K>0 the locus of positive triples is compact, since a
fixed positive product keeps legs away from zero when the
square sum is bounded. Its norm and log-product gradients
are independent unless all legs are equal. A constrained
extremum of S thus has
`1=λ a+ν/a` for each leg a, so there are at most two
different leg values. Write the repeated leg as t. The
ordinary sum at such a point is `2t+P/t²`, and t solves
```
2t²+P²/t⁴=N.
```
The left side is strictly decreasing for 0<t<m and increasing
for t>m, with minimum 3m². Thus there are exactly two candidates
`t_-<m<t_+`. The range of S includes every value between its
endpoints: in log coordinates `u_i=log(a_i/m)` the positive
locus is the boundary of the strictly convex compact disk
`Σ exp(2u_i)≤N/m²` in the plane `Σu_i=0`, so is connected.

To expand the two endpoint values put `δ=K/m²` and
`x=t/m−1`. The expansions are
```
δ=12x²−20x³+35x⁴+O(x⁵),
S/m=3+3x²−4x³+5x⁴+O(x⁵)
   =3+δ/4+x³−(15/4)x⁴+O(x⁵).
```
Thus the lower endpoint comes from t_- and the upper from t_+
for small K; their order cannot reverse elsewhere since a
common S, N, P fixes the cubic and the two repeated roots are
different. Put `y=sgn(x)√δ` and invert the analytic equation
near zero. It gives `x=y/√12+(5/72)y²+O(y³)), and therefore
```
S_± = 3m + K/(4m) ± K^(3/2)/(24√3 m²)
          − 5K²/(576m³) + O(K^(5/2)/m⁴).
```
The common fourth-order term cancels in the width, giving
the stated sharp coefficient. No general asymptotic count
of integral triples is being inferred from this real width.

An integral triple must have integer S, and the unordered
multiset of positive legs is determined by
```
T³ − S T² + (S²−N)T/2 − P.
```
Thus the number of unordered positive integer triples is at
most the number of integers in the S interval. An interval
of width less than one proves the asserted collision
exclusion. With signed Hadamard coordinates and fixed product,
the even sign changes and coordinate permutations just act
by permutations of the four quartet roots, so they do not
produce an additional quartet from one positive multiset.

## 2. Empty offsets in a superlinear window

Let Q be the product of primes below 101, let `m=Q^j), and
take `K=h²` with h a positive integer coprime to Q. Consider
a fixed compact window `α m^(2/3)≤h≤β m^(2/3)`, where
`0<α<β` and `β³<12√3`. Then the number of these offsets
*rejected by the S lattice alone* is asymptotic to
```
(φ(Q)/Q) m^(2/3) ∫_α^β [1−t³/(12√3)] dt .
```
Indeed, after subtracting 3m, the interval center differs
from `h²/(4m)` by O(m^(-1/3)) uniformly in the window.
Its half-width is `t³/(24√3)+O(m^(-2/3))`, with
`t=h/m^(2/3)`. So it misses all integers whenever the
fractional center is farther than this half-width from an
integer (the O(m^(-1/3)) ambiguity has no leading effect).

For an elementary count, split the real h range at
`h²/(4m)=j` for integers j. Each full block has length
Θ(m^(1/3)) and spans one period of the center. Within a block
the derivative of the inverse h as a function of center
changes by a relative O(m^(-1/3)), and t changes by
O(m^(-1/3)). The rejected part therefore has relative length
`1−t_j³/(12√3)+O(m^(-1/3))` for any representative t_j.
Actual endpoints can be sandwiched between two unions of
boundedly many intervals in the block using this error.
Counting integers coprime to the fixed Q in each such
interval gives its length times φ(Q)/Q with O_Q(1) error.
There are O(m^(1/3)) blocks and the two partial endpoints
also cost at most O(m^(1/3)). The formula follows by summing
and passing to the Riemann integral. All rejected offsets
lack integer triples; this is not a converse.

Nonetheless these offsets have real and integral local
solutions, by the same specialization as the earlier
[linear missing-shell theorem](heraclitus_pollock_integral_shell_onset_and_denominators_20261210.md).
At primes dividing m, fix one leg m and use the unit root of
`A²−(2m²+h²)A+m⁴=0`. The root lifts h², hence is a square
at odd such primes, and is 1 mod 8 at 2 by its equation.
The remaining legs are a square root a of A and m²/a.
Over the reals the larger root gives a positive solution.
At primes not dividing m, P is a unit and the prime is at
least 101, so apply the
[complete large-prime local criterion](pollock_inner_prime_local_sharp_threshold_20261210.md).

## 3. Transfer to unmarked five-root moment fibers

Set `M=4m²`. From any real or integral local triple, the
outlier M and the four entries `−M/4 ±a±b±c` with even
sign parity give centered moments
```
p₂=5M²/4+4N,     p₃=15M³/16−3MN+24P.
```
The signs give these formulas by direct summation, and all
entries are integral at every local prime. Translating by a
single large integer, if desired, gives positive real entries
and preserves the local/global distinction with the accordingly
translated moments.

For a hypothetical integral centered quintet with these
moments, the normalized cubic deficit from its positive
extreme is O(m²/M²), uniformly for our offsets. The
[sharp outlier location estimate](https://github.com/eliottcassidy2000/math/commit/8ace6d2faf54df66c944d73e8611ceac6835f5fc)
then confines the greatest entry to an interval of width
O(m³/M²)=o(1). That interval contains the real construction's
greatest entry M, so an integer greatest entry must be M.
Inverting the sign transform of the other four gives
a,b,c with denominator dividing two. Since their square
sum N is integral, the sum of their three squared
numerators is 0 mod 4, forcing all three numerators even.
So they would be integral, contradicting the S-lattice
exclusion. Distinct h give distinct square moments.
This yields a superlinear window of unmarked integral
local–global failures, without asserting that any of the
corresponding rational curves lack rational points.
