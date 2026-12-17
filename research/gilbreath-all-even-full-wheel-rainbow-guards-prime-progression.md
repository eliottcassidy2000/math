# Every even guard-cycle length occurs in the full wheel

**Theorem.** For every m≥2 there is an admissible set of 2m integer slots with a complete bipartite K_(m,m) of two-hit guards. All m² edge labels are distinct genuine primes in (H/2,H], where H is the slot span. Each guard modulus identifies exactly its named pair and no other pair. In particular the wheel permits every even simple cycle length ≥4. This does not assert that the slots can be made consecutive primes, nor that the span is optimal.

This extends [Heraclitus's exact spans through length 28](https://github.com/eliottcassidy2000/math/blob/2446a689a1ab44580d2441210447b63106d7d687/research/heraclitus-gilbreath-full-wheel-rainbow-cycle-spans-20-28.md) qualitatively, not numerically.

## A mixed-radix difference grid

Take a prime arithmetic progression of length 2m², with positive difference d, using [Green–Tao](https://annals.math.princeton.edu/2008/167-2/p03). Write its second half as P,P+d,…,P+(m²−1)d. Then P>m²d. Place the shores at
```
A_j = jd,                    0 ≤ j < m,
B_i = P + (m−1+mi)d,         0 ≤ i < m.
```
The signed cross differences are P+(m−1+mi−j)d. The quotient and reversed remainder of an index modulo m recover its unique edge: the whole grid of cross differences is exactly the second half of the progression, each used once. Its maximum is H=P+(m²−1)d, and its minimum P exceeds H/2. Same-shore distances are smaller than P. In a span H, a positive multiple of a guard q>H/2 can only be q itself, so reduction mod q has exactly the one named collision pair, even when the other edges of K_(m,m) have not been selected.

For an odd prime ℓ≤2m, one must have ℓ|d: otherwise any ℓ consecutive terms in the second half cover all residues and one is a multiple of ℓ, yet every term exceeds ℓ. This uses m²≥2m. The two shores thus occupy at most two residues at ℓ. At ℓ>2m cardinality alone leaves a missing residue. Passing from slot v to odd offset 2v preserves admissibility at odd primes and fixes parity. A simple alternating Hamilton cycle gives the requested 2m guards; more generally any simple bipartite edge subgraph of the grid retains exact pair-wise guard uniqueness. A longer ambient progression lets one force the step to be divisible by every prime in an additional finite bank: take a long tail whose terms exceed the largest bank prime, of length at least that prime.

The mixed-radix calculation was replayed for m=2,…,100 (338,349 cross labels); the proof uses the progression theorem, not a numerical search for prime progressions. Any such full wheel cycle has H≥(4−o(1))N log N as its length N→∞: the mod-six shore argument places N distinct primes in one reduced class in (H/2,H], where the prime number theorem in progressions gives (1+o(1))H/(4 log H). No comparable upper bound follows from this construction.

## Archive crosswalk and limits

- [October tournament chirotope/frieze](https://github.com/eliottcassidy2000/math/commit/2ba93dab07b14a9a816914ff86a5a73d298ff29f): an entry sign is a shadow of an oriented two-label formula. Here the exact difference and its digit pair are kept; a sign-only tournament would lose guard identity.
- [June witness-floor reduction](https://github.com/eliottcassidy2000/math/commit/96a12d37c6b3be812c4d011f82c2c1294afd999a): distinguish certifying a finite set of marked overlaps from proving physical realizability. Here a real prime labels every guard, while admissible vertex shifts are still not prime occurrence.
- [August centered quadrature audit](https://github.com/eliottcassidy2000/math/commit/bebac65a80e228cf659b5903f5fe2f0fbcc66e59): an observable on the right coordinates can be exact without recovering the underlying object. The cross-difference chart is injective for marked pairs, not a certificate of analytic or consecutive-prime occurrence.
- Atlas consulted first: [structure index](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/README.md) and its sparse exception charging distinction between certifying selected sites and every intermediary site.
