# Admissible prime tuples with programmable runs of late Gilbreath apices

[Euler's one-apex obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1797062394705359) uses a choice of two auxiliary prime residues to defeat a uniform cap-drop rule. The choice can be repeated independently: under a sublinear cap, **every binary program of polynomial length occurs in the residues of successive late apices**, already at the level of full prime-tuple admissibility.

Fix 7/12 < theta < 1 and set X = n log n. For all sufficiently large n, there is a common n-gap prefix that can be extended in 2^k distinct ways, for k = floor(X^(1-theta)), with the following properties:

- Every extension is a full admissible odd-prime tuple pattern with n+k half-gaps, all even and at most O_theta(X^theta).
- If A_j is the apex on the first n+j gaps, the vector (A_j/2 mod 2) for 1 <= j <= k can be prescribed arbitrarily. In particular one extension has *every one* of those k apices congruent to 2 mod 4 and hence nonbinary.
- The total span of the tuple is O(X). For any fixed program and n, the prime k-tuple conjecture for admissible linear forms would realize that pattern as a block of consecutive primes at arbitrarily large translates. The term k in the first two bullets counts program bits, not the number of prime linear forms.

## Two suppliers and one triangular map

Take n+1 consecutive auxiliary primes q_0 < ... < q_n above 3n, starting at the first prime above 3n. The prime number theorem gives q_n=O(X); also q_n >= cX since there are n+1 of them. All auxiliary gaps in this prefix are O(X^0.525) by [Baker–Harman–Pintz](https://doi.org/10.1112/plms/83.3.532). Write H=ceil(X^theta). After q_n place k consecutive disjoint intervals (q_n+(j-1)H,q_n+jH]. Each interval contains an auxiliary prime congruent to 1 and an auxiliary prime congruent to 3 mod 4 by the [short-interval prime number theorem in arithmetic progressions, Thorner–Zaman Theorem 1.1](https://arxiv.org/abs/2108.10878) with fixed modulus 4 and exponent strictly below theta. Both left and right ends are of order X because kH=O(X). Choose one candidate from each interval; successive chosen sites differ by at most 2H, including the join to the prefix.

The intended ordinary prime offsets are 2q_i, so their half-gaps are g_i=q_i-q_(i-1), all even. Write h_i=g_i/2. The integer absolute-difference operation commutes with multiplication by two; modulo two it is just XOR because sign disappears. At step j the required residue is therefore
`A_j/2 = sum_i binom(n+j-1,i-1) h_i mod 2`, with 1 <= i <= n+j.
The coefficient of the newest h_(n+j) is 1, while all previous h_i are fixed. The two candidates for q_(n+j) differ by 2 mod 4, giving the opposite parity for h_(n+j). Thus exactly one choice realizes each requested output bit. This is a triangular bijection between candidate choices and output programs, with no need to assume anything about the sign comparisons.

## Admissibility and what this obstructs

There are n+k+1 positions, all auxiliary primes greater than 3n > n+k+1 eventually. For each odd prime ell <= n+k+1, none of the offsets 2q_i is 0 mod ell, so that class is omitted. Larger ell cannot be covered by fewer positions, and parity omits the odd class. Hence all 2^k tuples are admissible simultaneously. Translate offsets to start at zero if desired.

For consecutive realization, first fix n and one program. Take a distinct auxiliary divisor larger than the span for each unmarked intermediate offset. CRT forces each such intermediate value to be composite on one progression, without ruling out any marked form at those divisors. For all other primes the original local admissibility is unchanged. The conditional application is to those n+k+1 linear forms, not to the auxiliary primes, and is the same use of CRT as in the [sharp cap-five witness](https://github.com/eliottcassidy2000/math/commit/0c5304a77358b66202e4dc1e833b8662fd7fd287). There is no claim here that a given large pattern occurs unconditionally.

For theta=3/5 the construction gives roughly X^0.4 freely programmable apex residues under an O(X^0.6) cap. This is stronger than one bad depth: neither a forced run of recovery nor a low-complexity restriction on the failure bits follows from that cap and full residue admissibility alone. The all-odd program has order-n depth but a polynomial-length run of failures anchored at its very first mark. In the actual Gilbreath conjecture the anchor is prime 2; that designated boundary excludes these artificial blocks as counterexamples. The binary digit being controlled is a certificate for nonbinary output when it is one, not a certificate for binary output when zero.

The structural dictionary is a prime-residue supplier attached to each new arc of an ordered path, followed by an invertible triangular Pascal read on the marked apices. It gives a deterministic adversarial contrast to random-model parity mixing: the same Pascal coefficients permit nearly fair parities when tape bits have fresh randomness and *arbitrary prescribed* parities when CRT-admissible tape bits are chosen in response to the read.

## Finite replay

Using n=32, k=10, and windows of length 100, start with the consecutive auxiliary primes from 89 through 263. In each window use its first prime in each class 1 and 3 mod 4. Enumerating the 1,024 programs, exact integer triangles verify all 10,240 chosen apices. The all-odd program has actual apex list (2,58,58,58,58,54,54,54,54,46), all 2 mod 4. This is an admissible tuple calculation, not a search for prime translates.
