# A four-shore adjacency gate for deep rough survivors

In the [midpoint-band test](https://github.com/eliottcassidy2000/math/blob/20b750b28e636e9ac78079f699d22c4c11a9582c/research/nemenyi-gilbreath-deep-rough-adjacency-two-residue-gate.md), let Q≥5 be odd, H²<Q, and let I have length L≤Q inside (Q²,Q²+2QH]. All composites that survive trial division through Q in I lie on one factor-midpoint band: they are A²−b² with one fixed A and with b of opposite parity to A. The earlier test keeps their common residue mod 4. Keeping two more bits makes a strict refinement without needing to determine A.

Partition the eight odd residues mod 16 into four disjoint classes:
`{15,7}, {3,11}, {1,13}, {9,5}.`
If A is even, b is odd and b² is 1 or 9 mod 16, while A² is 0 or 4, giving the first or second class. If A is odd, b is even and b² is 0 or 4 mod 16, while A² is 1 or 9, giving the third or fourth. Therefore **all rough composites in I belong to a single one of these four classes** even when the midpoint is not identified. If R_j are the four survivor counts, then
`number of primes in I ≥ ΣR_j − min(max_j R_j, 1+floor(sqrt(L)/2)).`
The second cap is inherited: all the radii have the same parity, and their squares span at most L. In particular two intervening rough survivors of different four-class marks force a prime between the proposed endpoints, even if they have the same residue mod 4.

A strict instance: Q=9, H=2, endpoints 101 and 109, so the window lies within (81,117] and has length 8. The sieve through 9 leaves precisely 103 and 107 in the open gap. Both are 3 mod 4, so the two-residue gate proves nothing here. Their mod-16 marks are 7 and 11, in different classes; the new gate certifies non-adjacency. Independent trial division shows both happen to be prime.

For an additional midpoint mark A the same reasoning keeps the set A² minus the appropriate square residues modulo any fixed power of two. All such tests use an absolute size condition and coordinated constraints among survivors. They do not transfer to the shallower polynomial sieve or provide a uniform signed-height bound for the prime-2 wall.
