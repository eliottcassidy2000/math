# Sharp one-erasure protection for the two-million row-161 augmentation

Keep Shannon's original ten-test panel Q intact, and allow the omission of any one test in the added bank (the omitted test is known). In the [complete row-161 clause census](https://github.com/eliottcassidy2000/math/blob/41ee84c61b1c735b1a6f524f37be207eae037630/research/shannon-gilbreath-two-million-sharp161-three-prime-augmentation.md) the four minimal rejection clauses are

- A={151,112927}
- B={61,341501}
- C={11,1893757}
- D={11,17,53,521,35731,39983,1225361}.

Under precisely those hypotheses the minimum added bank has seven distinct prime tests, and the sharp maximum modulus is 1,893,757. All six optimal banks are A∪B∪C plus one of D\{11}. In particular the seventh test can be 17. This is a robust augmentation of the given panel for the final prefix, not robust certification when a base test fails.

Proof: after every possible erasure the bank must still hit every clause. This is exactly the double-hit condition on each minimal clause, because every larger clause contains a minimal one. The three two-test clauses force all six of their tests. Those tests include just one representative of D, namely 11, forcing one more. Sufficiency follows by double hits, and the forced prime 1,893,757 proves the cutoff. Each surviving test in a clause rejects the associated bad leaf; if a clause is uncovered, the original census supplies a surviving bad leaf.

The same clauses give a closed reliability law, distinct from the six physical-read pairs. With the base panel intact and original test availability independent with probability p for each of the twelve distinct candidate primes, write q=1−p. The chance the available tests suffice is

    (1−q²)² [ p + q p (1−q^6) ].

The two independent A and B checks contribute the prefactor; if 11 is present it pays both C and D, otherwise 1,893,757 and at least one of the six alternatives in D are required. Under the inherited ceiling 1409, mandatory availability of 151,61,11 makes the success probability exactly p³, even if all eligible extras are bought. In this compiler it is the shared 11, not the six physical pairs, that controls the first failure mode.

This preserves the distinction between raw-reading erasures and loss of a whole prime test, and does not establish online prefix pruning or infinite renewal.
