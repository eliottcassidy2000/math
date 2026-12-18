# Minimal global prime banks for the cap-291 hub

For the [108-word hub and full depth-wise phase census](https://github.com/eliottcassidy2000/math/blob/13e0fe85a352c9b949aa7d82cd4e281a6651bc6b/research/gilbreath-hub-global-joint-prime-banks-depth123.md), a sufficient bank is a subset of the individually permissive primes whose physically surviving word sequences equal those of the entire such bank. Then:

- At depth two there are **exactly two inclusion-minimal banks**: {61,73,79,101} and {61,79,101,103}. Each leaves the same 32 sequences. Primes 73 and 103 substitute for one another only after the three compulsory primes have been applied.
- At depth three there is **exactly one inclusion-minimal bank**: {107,127,131,137,151,163,167}. It leaves 14,444 sequences. Each member has a private witness that passes *every other* individually permissive prime, so adding more primes cannot replace any one of the seven.

This is a finite wheel phase statement, not a claim of consecutive prime realization.

## Private witnesses

Number physical words from 0 to 107 by the [five successive block choices](https://github.com/eliottcassidy2000/math/blob/97d9112c5e8921cc5d35df01e1e93cdf74ef31e0/research/gilbreath-cap291-hub-five-blocks-exact-next-prime-clock.md), in their replay order. A private witness fails the listed prime and no other individually permissive prime at its depth. The full-bank-minus-one private counts at depth two are:
```
61: 544 witness (15,12)
73: 0
79: 64 witness (48,85)
101: 40 witness (39,85)
103: 0
107: 0
109: 0
```
The three compulsory primes 61,79,101 alone leave 64 sequences. Intersecting with 73 or 103 leaves 32; each of 107 and 109 separately leaves all 64, so even using both does nothing. This proves the exact two-bank classification, not merely three individually essential members.

At depth three the seven private counts are:
```
107: 88377 witness (0,6,2)
163: 31736 witness (0,84,1)
127: 18120 witness (0,102,0)
151: 16888 witness (48,84,2)
131: 6088 witness (36,90,19)
167: 2352 witness (0,90,0)
137: 700 witness (0,91,73)
```
Combined with the earlier sufficiency result this proves global uniqueness of the minimal bank. Note the 137 witness: it excludes substitution even though 137 contributes the smallest final deletion in the original sequence of tests.

## Exact replay recipe

Use O[0],…,O[107] from the five-block replay; merge duplicate offsets in each word. For each p up to 180m+1, build R_p(r) as the list of words all of whose endpoints avoid −r mod p. Keep the prime only if some row of phase boxes
```
H_p(r) = R_p(r) × R_p(r+60060) × ... × R_p(r+(m−1)60060)
```
is nonempty. For each word index i and slot j form an integer bit mask with bit r on exactly when i belongs to slot j of H_p(r). To check a tuple, AND the masks of its words; nonzero means a coherent start exists. Larger primes are automatic by the endpoint bound.

For each omitted prime p, choose any retained phase-box bank q, enumerate the union of its boxes, and keep the tuples failing p but passing every other retained prime. Used q was the earliest available prime in (107,163,127,151,131,167,137) at depth three; choose a size-minimizing q if desired. The counts above refer to *distinct physical tuples*: deduplicate by base-108 integer key before counting. For depth two the entire 108² universe is small enough to test directly.

The [hidden sieve interaction atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/signed-sieve-bipartite-covers.md) and the [coherence-versus-cost atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/README.md) separate local phase freedom from the common physical tuple. The private witnesses detect which constraints are intrinsic after *all* other readouts, not just impactful in one greedy ordering.
