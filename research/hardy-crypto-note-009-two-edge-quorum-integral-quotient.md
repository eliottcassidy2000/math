# Cyclic 44/223 — 000009: exact integral two-edge threshold bank quotient
Source: [pinned PPSS opening](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000009-hash-based-ppss/README.md), only high-level threshold setting. Independent incidence-lattice mathematics; no password, key, or protocol analysis.

## The theorem
For 2<=k<=n-2 let W have one row for each k-subset of n named vertices, with unit entries on its internal unordered edges. The integral edge lattice modulo the row lattice is
    Z^{binom(n,2)} / rowspan_Z W
    = (Z/(k-1))^{n-1} direct sum Z/binom(k,2).
Consequently its full integer diagonal reduction is binom(n,2)-n units, n-1 copies of k-1, and one binom(k,2) (combine prime factors if invariant factors in divisibility order are desired). For modulus M, the count of indistinguishable edge-weight assignments relative to zero is gcd(M,k-1)^{n-1} gcd(M,binom(k,2)). This formula is an incidence theorem, not a protocol claim.

## Elementary proof by four-cycle exchange
Denote formal edge generators e_ij. For distinct i,j,r,s choose another k-2 vertices outside these four (possible by k<=n-2). The double difference of the four clique rows with one choice from {i,j} and one from {r,s} is exactly e_ir-e_jr-e_is+e_js. Thus every alternating four-cycle relation is in the row lattice.
First quotient only by these relations. Fix anchor n. Let f_i=e_in for i<n. Every e_ij with i,j<n equals f_i+f_j+D for one common D: subtract f_i+f_j and exchange either of its two indices using one four-cycle relation with the anchor. The graph of pairs on n-1 vertices is connected. Conversely the displayed representation in independent f_i and D respects every four-cycle relation, so the quotient is free on n generators, with no hidden torsion.
Change basis to g_i=f_i+D. For i,j<n, e_ij=g_i+g_j-D; e_in=g_i-D. A k-clique row becomes
    (k-1) sum_{i in S, i<n} g_i - binom(k,2)D.
Two rows swapping anchor n and some i<n differ by (k-1)g_i. Their common other k-1 vertices exist. Subtract these multiples from any row to isolate binom(k,2)D. Conversely every row has exactly these divisibilities. This yields the quotient and proves no further Smith obstruction.

## The 4→5 microcosm
At k=4 the quotient is (Z/3)^{n-1} direct sum Z/6: only ONE binary ambiguity.
At k=5 it is (Z/4)^{n-1} direct sum Z/10: n independent binary ambiguities, n-1 of which lift to order four. Thus on 8 vertices and 28 edge coordinates the binary read rank falls from 27 to20 when the quorum changes from four to five. This is literal integral torsion at a threshold, not just an echo in cardinality.
For any k the binary nullity by k mod4 is 1,n,0,n-1 respectively for residues 0,1,2,3. The marked binary matrix rows are an explicit bridge between k-clique incidence and pair-of-tournament orientation masks.

## Replay
Enumerated all k-subset rows for n=4..12 and k=2..n-2 (8,014 rows); compared ranks mod 2,3,5,7,11 (225 separate exact rank eliminations). All agree. The integer result is the preceding quotient, not inferred from finite primes.

## Archival bridges
- [Balanced four-block full integral Smith lattice](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/05-knowledge/results/tournament_balanced_four_block_full_integral_smith_lattice_20261210.md): the same alternating square move generates the hidden lattice rather than aggregate parity.
- [Outer-chord first four-cycle signed root](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/research/erdos-outer-chord-first-four-cycle-signed-root-witness.md): alternating edge differences remove the shared coordinate.
- [Rank-10/11 downset incidence fibers](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/research/hadamard-star-rank10-exact-rank11-downset-incidence-fiber-census.md): higher subset measurements have a named-edge rank, not just count.
Compare Erdős's shuffled trace bank: here the two-edge observation space over characteristic zero is complete, yet the precise whole-integer quotient exposes the modular losses. No open-problem proof is claimed.
