# Carmichael: seven-prime minima cannot be insertion-isolated

**Status update:** A [concurrent sixteen-squared-prime certificate](https://github.com/eliottcassidy2000/math/commit/6466d73e982f89a4ac1d2030c583af8e2e56db00) supersedes the numerical bound below under the same hypotheses. The six-row proof here is retained as a shorter, direct-exchange certificate.

**PROVED**, in the fixed odd-part support problem. This extends the
[four-prime obstruction](https://github.com/eliottcassidy2000/math/commit/8c84199ee1ca937d054c3e2537cf6ffa62b14e0d).
A unique global minimum odd support with at most seven primes has a
cost-one insertion. If insertion is impossible at a unique global
minimum, the support has at least eight distinct odd primes.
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

## 2. Force six and seven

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

For row 5, split on e3. If e3>=3, the available demand 3²
forces 19. If e3=2 then e3=e7=2. Remove {3,7} and add 10837
if absent. That prime has cost two and odd demand 3²·7·43.
The removed residual powers are 3·7, and the refund f(7)=3 raises
their combined contribution to 3²·7. The single extra factor 43
is available. The resulting reservoir contains neither 3 nor 7,
and every other prime factor is retained. Thus 10837 is forced
on this subbranch. This gives seven distinct primes in all cases.

## 3. Force an eighth prime

Every sixth or seventh prime just forced has odd Euler factors
among the earlier primes of its row (for 19 and 10837, among
the original three). All have exponent at least two: otherwise
delete that exponent-one prime and refund its odd Euler factors
to retained primes, strictly lowering the cost.

The rows now have an eighth forcing witness:
```text
row / additional condition    eighth prime   odd demand if inserted
1, e3>=3                      19             3²
1, e3=2                       10837          cost-neutral exchange
2                             11563427       7·825959
3                             20141059219    3·7·43·11152303
4                             479548987      3·7³·43·5419
5, e3>=3                      127            3²·7
5, e3=2                       19571623       3·7·43·10837
6                             981754243      3·7·43·543607
```
In row 1 with e3=2, the same exchange {3,7} → {10837}
works as in row 5: it requires only e7=2 and one residual 43.
If the eighth prime were absent, its insertion or the stated
exchange would contradict the hypothesis. Every listed prime is
distinct from its seven predecessors. This completes the proof.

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
    (19, 2*3**2), (11563427, 2*7*825959),
    (20141059219, 2*3*7*43*11152303), (127, 2*3**2*7),
    (19571623, 2*3*7*43*10837), (981754243, 2*3*7*43*543607),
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
