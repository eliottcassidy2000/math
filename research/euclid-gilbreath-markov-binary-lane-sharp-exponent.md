# Three periodic tapes determine the sharp Markov cooling exponent

Use the [one-gate path count](https://github.com/eliottcassidy2000/math/blob/ad41b15c2feb3e0c67ba2bc0dfffab3c0e4958b4/research/euclid-gilbreath-one-gate-path-polynomial-small-ball.md) and [Littlewood's two-step lane rule](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood-gilbreath-depth122-binary-lane-exact-xor-and-gated-odd-lane.md). The T initial gate bits form the whole backward gate tape of a named apex at double-step depth T. Assume they come from a stationary irreducible binary Markov chain with transition matrix P. Let q_T(M) be the supremal probability of apex height above 1 over initial height tapes bounded by M; one can either allow the initial heights to depend on the gates, or maximize over deterministic tapes. Both give the same exponential rate.

For M≥3,
```
lim q_T(M)^(1/T) = max(P00, P11, sqrt(P01 P10)).
```
For M=2 the rate is P00, and the exact supremum for each T is the probability of the all-zero gate word. M≤1 has zero survival.

**Upper bound.** With M fixed, the one-gate argument restricts survival to O_M(T^(2M−4)) distinct input words, independent of how heights are chosen. In a two-state chain every path decomposes into self-loops and two-cycles with at most one unpaired transition: counts of 01 and 10 differ by at most one. Its probability is therefore at most C(P) times the stated maximum to power T. Irreducibility makes that maximum positive. For cap two no charged gate is permitted and only the zero word survives.

**Three lower bounds.** For each named gate word use a deterministic witness, so there is no need to choose heights in response to random gates. Regard T gate sites as ordered from the left; the right endpoint of the backward height interval is one site farther.
- Zero gates: start with a left boundary spike of height 2 and zeros elsewhere. The spike persists.
- All-one gates: start with height 3 at the left endpoint and 1 elsewhere. The first double step gives a single left spike of height 2; the new gate lane is zero, so it persists.
- Alternating gates, starting with 0: start the height tape with 3,0,1,0,1,0,... . The first double step gives 3,1,1,..., because a pair from {0,1} gives its XOR under either gate. The new gate lane is all ones. The second double step gives 2,0,0,..., and the gate lane is now zero, so it persists.

The probability exponents of these tapes are respectively P00, P11, and sqrt(P01 P10); when one exponent is zero that word is unnecessary. In particular iid Bernoulli(p) gates have sharp rate 1−p at cap two and max(p,1−p) at any fixed cap at least three. Anti-persistence can dominate both constant words in the Markov model. This is a stochastic obstruction for a *given certified binary gate lane*, not a distribution law for primes or a uniform leading-wall certificate.
