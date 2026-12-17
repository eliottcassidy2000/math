# A quadratic prime wheel can force switching without terminating the run

The [degree-two wheel obstruction](https://github.com/eliottcassidy2000/math/blob/d90c555b5fa6214aa01858f86e51a320c00ee990/research/gilbreath-fixed-stride-prime-wheel-degree-two-boundary.md) gets unbounded wheel-admissible prefixes by choosing one intercept that avoids the quadratic image at every wheel prime. Here **neither constant offset survives even modulo 3**, but a single two-offset, period-three rule passes any finite wheel.

Use the nominal path 4j²+β and offsets {0,4}. Require β=2 mod 3. The only offset that avoids 3 is 0 at j=0 mod 3, and 4 at j=±1 mod 3. In particular there is no constant offset that serves even three consecutive indices. Write E(j)=0 on multiples of 3 and E(j)=4 otherwise.

At p=2 choose β odd. At p=5 take −β=2, so both −β and −β−4 are nonsquares (they are 2 and 3 modulo 5). At any odd p≥7 there exists x such that x and x−4 are both nonzero nonsquares. Indeed χ the quadratic character satisfies
```
Σ_x (1−χ(x))(1−χ(x−4)) = p−1.
```
The correlation Σχ(x)χ(x−4)=−1 follows by counting z²=x(x−4) using (x−2−z)(x−2+z)=4, with p−1 choices of one nonzero factor. The terms at x=0 and 4 contribute at most four in total; all other terms are four precisely at simultaneous nonsquares. Therefore there is at least one such x for p≥7. Set −β=x. Both offsets are then safe at every index for that prime, since 4j² is a square.

For a finite wheel combine these independent β choices by CRT. Thus every checkpoint 4j²+β+E(j) avoids the wheel for all j, and the forced modulo-three selection is the same for every wheel. This is not the ordinary linear finite-offset theorem: only the residue image of a quadratic can leave both alternatives safe at large primes.

For each fixed finite prefix j=0,…,M−1 the marked offsets h_j=4j²+E(j) are distinct, and the linear forms β+h_j are admissible, even with β fixed to 2 mod 3 by parameterizing that progression. At any omitted integer t between the first and last marks, impose a separate composite guard β+t=0 modulo a fresh prime larger than the span. Exactly as in [the two-slope guard argument](https://github.com/eliottcassidy2000/math/blob/8f9292032695583853fe42fd4bca92bb971d4691/research/gilbreath-hot-periods-do-not-force-finite-cumulative-palette.md), these guards preserve admissibility. The [prime-tuples conjecture in linear-form form](https://arxiv.org/abs/1311.7003) would therefore realize each fixed prefix as actual consecutive primes at arbitrarily high β, with the same quadratic coefficient and the same named switching rule. No unconditional placements are asserted.

The distinction from [finite cumulative-offset prime boundaries](https://github.com/eliottcassidy2000/abstract-structures/blob/845571d1ce0f1f595ab571f5bc63f105150e18b1/concepts/guarded-computation/gilbreath-finite-offset-prime-boundary-crt-cover.md) is that individually blocked tracks only terminate the run if they can be blocked at the *same* time. Here the two modulo-three obstructions require disjoint times and all other wheel primes may block neither track. Successive gaps grow with j; the example does not produce a fixed band cap or a Gilbreath wall witness.

**Actual short prefixes.** An Eratosthenes sieve through 10,000,000 found four consecutively realized five-checkpoint prefixes and none of six checkpoints with all six endpoints below the cutoff. The five-checkpoint starts are 2,128,031; 4,272,461; 7,594,751; 9,629,891. The first block is (2,128,031, 2,128,039, 2,128,051, 2,128,067, 2,128,099), with full gaps (8,12,16,32). The scan compares each prime against the next actual primes one at a time and verifies the exact prescribed offsets. This is an unconditional finite witness, not a length-uniform construction.
