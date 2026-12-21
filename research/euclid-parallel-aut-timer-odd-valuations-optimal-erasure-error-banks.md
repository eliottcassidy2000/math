# Optimal erasure- and error-resistant odd-valuation banks for parallel ordinary timers

[Littlewood's plateau argument](https://github.com/eliottcassidy2000/math/blob/e1b96223daf620caeccf3c64253f6fc6b6863dfe/research/littlewood-parallel-timer-odd-order-reader-sharp-budget.md) gives k exact odd-prime valuation queries for k independent e=2 clocks. There are prime-isolated families whose optimal banks tolerate **t announced erasures in k+t reads**, or **t arbitrary erroneous integer reports in k+2t reads**. Both lower bounds hold for *any* fixed family, even adaptive queries and with each stopping rung given for free. Achievability chooses the timer primes; arbitrary preassigned timer primes need not have those parity rows.

## Make the actual valuation matrix

Choose s distinct small odd probe primes q_j, and k positive increasing integers x_i (for example i). Give clock prime p_i the congruences
```
p_i ≡ 1 + q_j^(x_i^(j−1))  (mod q_j^(1+x_i^(j−1))),  j=1,…,s.
```
These are compatible by CRT and coprime to the modulus. Choose distinct realizations p_i≥5 in a common sufficiently late dyadic interval, which is possible by the [prime number theorem in fixed progressions](https://academic.csuohio.edu/soprunov-ivan/wp-content/uploads/sites/93/2023/02/primes.pdf) (also when two congruence classes agree). Being in one interval gives the [ordinary-Aut prime isolation](https://github.com/eliottcassidy2000/math/blob/600ed20cf3a1911edc18e2f55c4aefaf6d1edf74/research/automorphism-tower-parallel-prime-isolated-ordinary-timers.md); take all p_i larger than the q_j.

From |AGL₂(F_p)|=p³(p−1)²(p+1), the timer-prime probes have rows 3e_i and the designated q_j have rows 2(x_1^(j−1),…,x_k^(j−1)). The fixed companion orders are known constants, and the terminal permutation-bank factors add only powers of two. Thus these are actual odd valuations of the terminal finite groups, not an externally chosen linear measurement.

Any k rows of this systematic matrix are independent. Eliminate the coordinate rows: what remains is a square generalized Vandermonde submatrix on positive nodes and distinct exponents. A nonzero linear combination of m distinct monomials has at most m−1 distinct positive roots: divide out its lowest power and apply Rolle's theorem inductively to its derivative. Hence this submatrix is nonsingular. Taking s=t protects against t erasures. Taking s=2t gives distinct response vectors differing in at least 2t+1 coordinates; at most t altered reports then have a unique consistent height vector, which can be found by trying k-subsets. More generally s=t+2e protects against t erasures and e errors simultaneously.

## Adaptive lower bounds

Work inside a sufficiently wide product of local stopping plateaus, as in the original plateau proof. There are only finitely many odd-prime coefficient rows for a fixed bank of timers. Choose the width so that for every set of at most k−1 rows there is an integer null vector h staying inside the box from its center. This choice is uniform over those finitely many sets.

For announced erasures, erase the first t queries. With at most k+t−1 total reads the surviving transcript has fewer than k rows, so two plateau inputs are indistinguishable. For t errors, answer the first k−1 queries truthfully at the center and choose a second input by its nonzero null vector. The two inputs give exactly that initial joint transcript. At most 2t further queries remain if the budget is k+2t−1. On the first at most t of these remaining queries answer as the first input, and on the rest answer as the second. This constructs one adaptive transcript; relative to either true input at most t answers are erroneous. All supplied stopping times agree. Hence no such strategy succeeds uniformly. The combined bound follows by first announcing the erasures and then applying that same strategy to the remaining queries.

This is an exact readout result for independent ordinary timers, not a way to make one timer programmatically update another.
