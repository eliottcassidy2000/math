# Carmichael: six-prime minima cannot be insertion-isolated

**PROVED**, in the fixed odd-part support problem. This extends the
[four-prime obstruction](https://github.com/eliottcassidy2000/math/commit/8c84199ee1ca937d054c3e2537cf6ffa62b14e0d).
A unique global minimum odd support with at most six primes has a
cost-one insertion. If insertion is impossible at a unique global
minimum, the support has at least seven distinct odd primes.
Neither uniqueness nor nonuniqueness for general larger supports
is resolved.

For an odd representative u, put S=supp(u), R=u/rad(u),
τ(p)=v₂(p−1), f(p)=(p−1)/2^τ(p). At fixed odd totient part
D=R product_(p in S) f(p), the cost is sum τ(p).
A cost-one prime q=2d+1 absent from S is insertable if d divides R.
A cost-neutral exchange removing A and adding B is valid if
R product_(p in A) f(p) / product_(q in B) f(q) is integral and
supported on the resulting support. These are the exchange rules of
the preceding note.

## 1. The first five forced primes

Assume no insertion and a unique global minimum. An absent prime
with an available cost-one insertion must be present. An absent
prime with a valid cost-neutral exchange must be present too:
otherwise the exchange gives a different support attaining the
same minimum.

First 3, 7 and 43 occur, each at exponent at least two. Indeed
3 has odd demand 1; once it is present its exponent cannot be
one because it could otherwise be deleted to lower the cost.
Then 7 has available odd demand 3, and if its exponent were
one then its odd Euler factor could be refunded to 3.
Similarly 43 has demand 3·7, and can be deleted at exponent
one by refunding that demand to retained primes.

Write e_p for the exponent in u. The insertion and exchange
arguments in the four-prime proof force the following additional
primes, with no upper-support assumption needed for the forcing:
```text
e43     e7       two further forced primes
2       2        5419, 8429
2       3        5419, 58997
2       4        5419, 1238917
2       >=5      5419, 14407
>=3     2        77659, 5419
>=3     >=3      77659, 543607
```
For clarity, in the first four rows 5419 is forced by exchanging
43 for 5419 (the spend beyond the refund is 3·43, with exactly
one residual 43). The primes 8429, 58997 and 1238917 are forced
by exchanging {7,43} for the indicated cost-two prime; their
demands are 7²·43, 7³·43 and 3·7⁴·43, respectively. At e7>=5,
14407 is directly insertable if absent, with demand 3·7⁴.
In the last two rows 77659 has available demand 3·7·43².
When e7=2 the exchange of 7 for 5419 consumes its unique
residual 7; when e7>=3 the demand 3·7²·43² forces 543607.
Every prime in these two extra columns has its odd Euler
factors entirely in {3,7,43}. If its exponent were one, deleting
it and refunding those factors would lower the cost. Thus both
additional primes in every row have exponent at least two.

## 2. Forces six and seven

Using only the minimum residual exponents just obtained, the following
cost-one insertions must already be present. A dash marks the column
where an exchange rather than an insertion is used below.
```text
row   sixth prime  its odd demand         seventh prime  its odd demand
1     5074259      7·43·8429              3928200587     43·5419·8429
2     825959       7·58997                248613359      7²·43·58997
3     11152303     3·7³·5419              479548987      3·7³·43·5419
4     4235659      3·7²·14407             11152303       3·7³·5419
5     420828703    3·7·43²·5419           —              —
6     22831747     3·7²·77659             159820459      3·7²·543607
```
Each displayed demand divides the reservoir of its row and does
not require any residual factor at the sixth prime. All displayed
primes are distinct within the applicable row.

For row 5, suppose the support has at most six primes. It must
then equal {3,7,43,5419,77659,420828703}. If e3>=3, insert 19
with demand 3², contradicting the hypothesis. Thus e3=e7=2.
Remove {3,7} and add 10837, a cost-two prime absent from this support.
Its odd demand is 3²·7·43. The removed residual powers are 3·7,
and the refund f(7)=3 raises their combined contribution to 3²·7.
The single extra factor 43 is available. The resulting reservoir
contains neither 3 nor 7, and every other prime factor is retained.
This valid cost-neutral exchange contradicts uniqueness.
The six cases now exclude every support of size at most six.

## Exact arithmetic replay

All new primality and demand checks use integer trial division.
For the new insertion table and final exchange, the following
expands the factorizations and verifies primality without a
probable-prime test:
```python
from math import isqrt
pairs = [
    (5074259, 2*7*43*8429), (3928200587, 2*43*5419*8429),
    (825959, 2*7*58997), (248613359, 2*7**2*43*58997),
    (11152303, 2*3*7**3*5419), (479548987, 2*3*7**3*43*5419),
    (4235659, 2*3*7**2*14407),
    (420828703, 2*3*7*43**2*5419), (10837, 4*3**2*7*43),
    (22831747, 2*3*7**2*77659), (159820459, 2*3*7**2*543607),
]
for q, demand_with_two_part in pairs:
    assert q == 1 + demand_with_two_part
    assert all(q % d for d in range(2, isqrt(q)+1))
```
The search for demands can enumerate divisors of the six minimal
reservoirs, but the proof only needs the listed witnesses. The
unresolved step at the next support size is not numerical primality:
it is closing the case tree as newly forced primes introduce
different refundable factors.
