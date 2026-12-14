# A composite-parent witness extends to a nonlinear family, conditional on Hypothesis H

Hadamard's [actual least pairs and certificates](https://github.com/eliottcassidy2000/math/commit/a95cb482c0deeab6a173693886d22f56efbb2754) give hard-progression primes with simultaneous minus phase at 131 and 263 and full row counts (1,3). The two nonlinear cofactor shapes were (3,2) and (5). Under [Schinzel–Sierpiński Hypothesis H](https://pldml.icm.edu.pl/pldml/element/bwmeta1.element.bwnjournal-article-aav4i3p185bwm), both least examples lie in infinite families of exactly the same shape and with **exactly the same fixed composite-parent factors**. This does not assume an unproved finite scan and does not claim unconditional infinitude.

Use the following witness data; primality and the represented row counts at the original points were established in the linked certificate.

| Moving exponent e | Fixed companion factor B | q₀ | Fixed stripped-parent divisor c | Remaining original parent prime |
|---:|---:|---:|---:|---:|
| 2 | 31³ | 38119 | 41422247 | 273801433 |
| 5 | 1 | 2530111 | 13·59 | 35416350033570140791604157547153 |

Set M = 840·131·263·11·B·c and q=q₀+Mt. Apply Hypothesis H to the three polynomials
  q,   P=3144Bq^e−263,   T=(262Bq^e−11)/c.
The third has integer coefficients after substitution: the constant numerator is divisible by c, and the other coefficients contain M. The stripped parent (P+131)/12 is cT. The companion (P+263)/4 is 786Bq^e.

**Irreducibility.** Before the affine substitution the middle polynomial is Eisenstein at 263, and the numerator of the last at 11. Division by c and invertible affine substitution over Q preserve irreducibility. All leading coefficients are positive.

**No local obstruction.** For primes dividing M, the values of all three polynomials are constant modulo the prime, except that division by c needs extra care. In fact T(t)−T(0) is divisible by M/c, so every prime divisor of M other than a prime appearing exclusively in c is immediately covered. For those primes, make the step **Mc instead of M**, so T(t)−T(0) is divisible by M for every t. The three values at t=0 are primes not dividing M. With this strengthened step, at an uncontrolled prime the three polynomials retain their degrees (their leading coefficients have only controlled prime factors). Their product has at most 2e+1 roots; every prime at most 2e+1 divides M. Thus no uncontrolled prime is fixed either. In the rest of the proof use the step Mc.

**Exact full counts, not just some representations.** For all sufficiently large simultaneous prime triples, the primes q, P, T are distinct from the fixed factors in their respective rows, and coprime to 131 and 263. At 131 the row variable X=(P+131)/4 has factorization 3cT; at 263 it is 786Bq^e. Congruence modulo M keeps q modulo 263, T modulo 131, and P modulo both moduli, and preserves the hard phase modulo 840. Therefore, for N=PX in each row, the entire indexed divisor box of N² has the same exponents and the same residues as in the original witness. The full number of divisor hits d≡−N mod r, d<N is half the number of all hits: d↔N²/d preserves the target and never fixes an allowed hit because N is a unit modulo the odd row modulus. The sizes of the divisors need not be in the same order as in the least witness. Consequently the counts remain (1,3), with composite stripped parents cT in both families.

The finite witness is doing two separate jobs: it pins the exact row phase and it certifies admissibility at the finite list of small or controlled primes. It supplies neither infinitude nor an all-input Erdős–Straus proof on its own. The [Dickson fixed-window argument](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos242-dickson-fixed-window-obstruction.md) uses the same frozen phase but linear prime forms; the quadratic and fifth-power forms above require the nonlinear hypothesis.

Independent atlas/archive draws: [Berggren observation lag](https://github.com/eliottcassidy2000/math/commit/a9b1c7410825222bc9d22d3e474d0416e174132b) distinguishes motion of the object from stability of its readout; [Cartier markings on Pascal carry orders](https://github.com/eliottcassidy2000/math/commit/07571443d7a2c7c2aeebe05711c697c3baaa6f0d) distinguishes preserving a quotient from preserving a named coefficient; [Golay repair and bracketing](https://github.com/eliottcassidy2000/math/commit/518af4cbf29eaf2064a507aab1476e2b3bfbb07a) warns against replacing actual composite factorization by a rephased proxy. Here the exact factor template plus the marked residue gives the required transport.
