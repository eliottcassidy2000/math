# A Pell row that can be dropped without losing the joint CRT test

The [odd-coset genus reduction](https://github.com/eliottcassidy2000/abstract-structures/blob/f8c4c1f6f2d8702a4a51787c081c5ccf67844f43/abstract-concepts/collatz-pell-square-coordinate-odd-coset-genus-drop.md) certifies 2,686 individual width-86 prime rows on a supplied compatible old phase. That fact by itself does not allow those rows to vanish from a simultaneous third-square test. Here is a stronger removal rule and a nonempty bank certified by it.

## Peel on the clock remaining after all other rows are fixed

Fix a common old exponent class e=e0+M j. At p let h_p denote the order of the original unit raised to M and let
```
b_p = h_p / gcd(h_p,2).
```
It is a valid period in j for the squared-coordinate test, even if a specific compressed read has a smaller period. Represent each square row by an allowed residue set mod b_p. Any additional constraint in j must be included with a known period as a retained row, or already absorbed by M. The assertions below concern existence of a **common phase** for the stated finite family of modular square constraints, not an integral square.

For a row p, set L to the lcm of every other retained period and
```
h'_p = b_p/gcd(b_p,L),     D'_p = (p−(6|p))/h'_p .
```
Once any choice of j modulo L is fixed, varying j in that class reaches a coset of order exactly h'_p in the squared torus. If p is nondegenerate and its **smaller** coset passes the genus bound, then every choice meeting the other rows extends to meet p too. In particular removing p preserves the existence of a joint solution, not just its individual local satisfiability.

Specifically put g=D'_p−1 for even D'_p and g=D'_p for odd D'_p, and b=2 for split even-pole cases, zero otherwise. The sufficient test is
```
p−(6|p) > 2D'_p + 2g sqrt(p) + b .
```
This follows by applying the earlier quotient theorem to the power map with index D'_p. The phase class produces a coset (a translate can change the Laurent coefficients but does not change the nondegeneracy conditions). The strongest certificate records the residual order and checks the inequality there, not at the original subgroup order.

The rule can be iterated. A batch certified in one round is also safe to remove sequentially: fixing fewer other rows cannot destroy the already proved ability to extend any surviving residue assignment. To construct a modular solution, start with a solution of the retained rows and restore the peeled rows in reverse order. Each restoration preserves the current assignments modulo their lcm. A degenerate row is not eligible for this deletion rule. No arbitrary choice of local witnesses is being glued.

## Exact bank through 30,000

Use the archived conservative phase support and all 3,242 rows from 7 through 30,000. Compute each residual order by subtracting, from each exponent in b_p, the largest available exponent among the other clocks, flooring at zero. This does not require constructing the large common lcm. Under row nondegeneracy, **312 rows can be removed from the joint test**. In 296 of them the entire squared clock is available; the other 16 remain certifiable on a proper coset. For example p=13,007 has original squared period 6,503, but only order 929 after the other rows are fixed. That smaller orbit already passes Hasse–Weil. The replay certifies all 312 against the original full set of competing clocks. Independently, after deleting them and iterating this particular inequality, no further row is dropped. The primes 8191 and 17443 remain; the large-factor vetoes on the degenerate locus are not removed.

The count 312 is not in addition to 2,686: it is a subset justified even when the entire retained joint phase test is imposed. Under a smaller actual family of constraints one can recompute L and may be able to peel more. This is a reduction of a finite joint CRT problem, not a solved width-86 prefix, a third square over the integers, or a proof of Collatz.
