# Projecting the Sierpiński triangle onto the clock of 78,557

Start Pascal's recurrence from one live cell and reduce all entries modulo two. For row n and position j the cell is live exactly when j is a bitwise submask of n. Thus a uniform live cell in the first 2ʰ rows is a string of h independent choices (time bit, position bit) in {(0,0),(1,0),(1,1)}. There are exactly 3ʰ cells, and a row has weight w(n)=2 to the power of the number of ones in n. Here 3,9,27 count actual cells. The three choices have permanent bit meanings. An unmarked ternary tree or an ordinary Collatz inverse tree has no preferred assignment of those meanings.

The triangle is also the exact losing set of an ordinary three-heap Nim slice. Send (n,j) to (j,n−j,n) for 0≤j≤n. The three heaps have XOR zero exactly when j+(n−j) is carry-free, precisely the live-cell condition. Mutually exclusive first and second heap bits give the same three branches at every scale. Taking the first two heaps to have sizes d and n−1 specializes this Nim test to the parity of the simplex number binom(n+d−1,d). On the fifteen Petersen edges another exact Nim observable is computed by two rounds of incidence propagation. [Petersen Nim map](PETERSEN-TWO-TICK.md)

**PROVED.** For k=78,557 the multiplicative detectors of Selfridge's cover can themselves be read on the same automaton. Work on a ring of p cells, with a cyclic translation S. Run the update I+Sᵏ from one cell. At time 2ⁿ the state is the sum modulo two of the seeds at 0 and k·2ⁿ modulo p. For an odd p the cell −1 is lit precisely when p divides k·2ⁿ+1. The [unique minimum seven-prime cover](../../../research/sierpinski-78557-unique-minimal-cover-and-five-candidate-barriers.md) says that for this k and every n at least one of those seven cells on their respective rings is lit. A second, independent use of Pascal parity weights the exponent n by its row population. The two time variables are n and 2ⁿ.

## Exact cell counts, including the factor 19

The incoming [Petersen–Singer and infinite-cone calculation](../../../research/petersen_singer_determinant_fermat_and_sierpinski_cell_weights_20261213.md) establishes the three Fourier modes, their all-depth continuation, and first-witness cell counts. Here we apply that transform to overlapping divisibility events and to the full Ogg and polygon prime lists. The [companion finite-ring result](../../../research/shifted_rule90_inverse_clock_odd_rail_forced_20261213.md) forces primes of odd doubling order.

For a set X of residues modulo 36, let Wₕ(X) count all live cells in rows 0≤n<2ʰ with n mod 36 in X. For h=2+6s, s≥0, there exist three elementary integer coefficients depending only on X such that

**9Wₕ(X) = a·729ˢ + b·27ˢ + c·57ˢ.**

Write r=4k+l for the representative 0≤r<36. Each r in X contributes w(l) to a, w(l)c₃(k) to b, and w(l)c₉(k) to c. Here c₃ is 2 on multiples of 3 and −1 elsewhere. The function c₉ is 6 on multiples of 9, −3 on the other multiples of 3, and zero elsewhere.

To see this, remove the low two time bits, leaving the higher time bits modulo 9. Their weighted distribution after six positions is the cyclic polynomial product of (1+2z^(2ʲ)) for 0≤j<6, modulo z⁹−1. The exponents permute the six units modulo 9. At the trivial character the product is 3⁶=729. At an order-three character the pair of conjugate factors has product 3 and occurs three times. At a primitive ninth root the product is 2⁶Φ₉(−1/2)=57=3·19. Each further block of six has the same transform. The inverse Fourier sum at the three orders gives the formula. In particular 19 occurs as a cyclotomic norm before any primes are chosen for the detector. For general weights (1,u) on the two time bits the primitive mode is 1−u³+u⁶. The choice u=2 is the number of permitted positions when the time bit is one.

| Rows selected by p dividing 78,557·2ⁿ+1 | a | b | c |
|---|---:|---:|---:|
| 3 | 27 | 0 | 0 |
| 5 | 18 | 0 | 0 |
| 7 | 27 | −9 | 0 |
| 13 | 12 | −12 | 0 |
| 19 | 6 | 6 | −12 |
| 37 | 4 | 8 | −12 |
| 73 | 9 | 6 | 21 |
| No Ogg prime among these seven divides | 8 | 16 | 12 |
| None of the five polygon primes divides | 20 | 4 | 12 |

Events in the seven prime rows overlap. In the last line the five polygon primes are {3,5,7,11,19}. The detector at 11 requires n≡6 mod 10, so every hit there is already a hit at 3. Their five missing residue classes modulo 36 are 3,11,23,27,35. They have limiting share **20/81** of all live cells.

**Allowing the entire Ogg list.** The five Selfridge primes also on Ogg's list leave precisely 3,27 mod 36. The other Ogg primes that can hit these odd rows are 47 at 12 mod 23, 59 at 9 mod 58 and 71 at 4 mod 35. Their odd moduli 23,29,35 are pairwise coprime and coprime to 36. For any fixed odd modulus m, the weighted high bits become asymptotically uniform modulo m. At every nontrivial character the magnitude of each normalized factor (1+2z^(2ʲ))/3 is bounded strictly below one, since squaring permutes odd-order roots. This also proves independence from any fixed low bits and applies along all h. The Chinese remainder theorem therefore gives the exact limiting fraction of live cells whose row term has **no Ogg prime divisor** as

**(8/81)(22/23)(28/29)(34/35) = 23,936/270,135.**

The first such positive row n=3 is already 628,457=73·8,609. Conversely each of the two exceptional classes in the seven-prime certificate has some rows rescued by larger Ogg primes. This quantifies the difference between the full prime list and the restricted certificate. The geometric Ogg test for a fifteen-orbit is a different question with [two positive characteristics](OGG-PETERSEN-TORSION.md).

## A single ternary branch on the dyadic Fermat exponents

**PROVED.** For m≥1 put Fₘ=2^(2ᵐ)+1. At every precision a≥2, as m runs through one period 2·3^(a−2), the residues of Fₘ modulo 3ᵃ visit *exactly once* every x with v₃(x−2)=1. In particular modulo 9 the orbit is {5,8}, and modulo 27 it is {5,8,14,17,23,26}. These are single compatible cycles of x↦(x−1)²+1. Indeed 4 has order 3^(a−1) modulo 3ᵃ since v₃(4ᵗ−1)=1+v₃(t). Also 2 generates the units modulo every positive power of 3, by this order and its reduction modulo 3. Thus 4^(2^(m−1)) traverses exactly the principal units whose difference from 1 has valuation one.

For any k with v₃(k+1)=1 there is therefore exactly one m modulo 2·3^(a−2) with 3ᵃ dividing k·2^(2ᵐ)+1. The target −1/k is a principal unit at distance exactly 1/3 from 1. Each solution class has three lifts in m at the next precision and exactly one of them wins. For k=78,557 the following are the least positive representatives.

| Divisor | 9 | 27 | 81 | 243 | 729 | 2187 |
|---|---:|---:|---:|---:|---:|---:|
| Period in m | 2 | 6 | 18 | 54 | 162 | 486 |
| First m | 2 | 6 | 12 | 12 | 66 | 228 |

This has an exact interpretation for the **signed** odd Collatz map C(u)=(3u+1)/2^v₂(3u+1). Take e=2ᵐ, k positive odd with v₃(k+1)=1, and u=−(k·2ᵉ+1)/3. It is an odd integer and C(u)=−k. The unique class just determined is precisely the class in which this particular direct predecessor u is divisible by 3^(a−1). A multiple of three has no odd predecessor under C, so the increasingly high divisibility describes an obstruction at one inverse step. It does not count inverse steps. On the positive integers the same formula is an inverse step for 3u−1. For k=1 the ternary Fermat orbit is entirely filled by units and all Fₘ are 2 modulo 3 for m≥1.

## Which facts transfer to simplex sums and Fermat primality?

The simplex S_d(n)=binom(n+d−1,d) is odd for n≥1 precisely when (n−1) and d have disjoint binary support. This is the Pascal-triangle predicate on the two addends d and n−1. The ranks 2,3,6,18,36 have lcm 36. Four of them (2,3,18,36) are exact orders of 2 in Selfridge's prime cover. The missing rank 6 can never be such an order at a prime, since 2⁶−1=3²·7 and the prime orders are 2 and 3. The cover also uses orders 4,9,12. A parity predicate can constrain a sum while discarding its size. [Dyadic simplex measures](SIMPLEX-DYADIC.md) · [Ternary rank lifting and additive results on 78,557](POLLOCK-TERNARY-DIMENSIONS.md)

A different exact evaluation of a Pascal row gives ∑_{j submask of n}2ʲ=∏_{i set in n}(1+2^(2ⁱ)). The factorization follows by choosing whether to include each available bit. It survives a composite Fermat factor, starting with F₅=641·6,700,417. Even a perfect reconstruction of these rows leaves Fermat primality undetermined. More decisively, an odd prime p divides Fₘ exactly when the multiplicative order of 2 modulo p is 2^(m+1). Each fixed prime can hit just one index. Thus **no finite Selfridge-style prime cover can certify compositeness of every Fₘ beyond any threshold**. An all-index argument of this kind would need a growing supply of proper factors, with a rule ensuring a factor strictly smaller than each targeted Fₘ. [Known Fermat primes and open status](https://mathworld.wolfram.com/FermatNumber.html)

Reproduce the detectors, Fourier count checks, and all ternary precision tests through 3⁹ with `python3 05-knowledge/results/nim39_fraction_dynamics_20261210/sierpinski_clock_78557.py`.
