# Time shifts propagate eleven-step amplitude exclusions to unbounded height

Let P=3^7=2187, Q=2^11=2048, and R=P/Q. For an indefinite eleven-step plus or minus itinerary, its positive escape amplitude at macro time n is R^n times its initial amplitude. Given any hypothetical ratio r=A_-/A_+ of two positive integer starts, advancing one or the other rail shows that rR^j is also realized for **every integer j**. This takes suffixes of two fixed ordinary orbits, not formal backward steps. Therefore a single exclusion in a time-shift orbit excludes every rational ratio in that orbit.

## Consequences of the two-ended sieve

Apply [the two-ended amplitude sieve](https://github.com/eliottcassidy2000/math/blob/c673a15e94eeb2219dc976dca5c13f5428d71e56/research/lagrange-plasma-two-prime-amplitude-ratio-sieve.md) to rR^j for large positive j. The reduced denominator is uniquely even, and the reduced numerator is uniquely divisible by 3. Their valuations must be multiples of 11 and 7 respectively, giving the invariant restriction
```
      v₂(r) = 0 mod 11,   v₃(r) = 0 mod 7.
```
Thus normalize at 2 and at 3 separately, using different integer j if necessary. The 2-unit representative must have numerator congruent to ±denominator mod 2^11; the 3-unit representative must have numerator congruent to ±denominator mod 3^7. The valuations of the corresponding nonzero difference must still pass the earlier sieve. Equality normalized to 1 is already excluded. Also, if any reduced representative in the entire shift orbit has height <=1,048,576, the finite census excludes the original r, regardless of its height.

**Ratios with no prime factors outside {2,3}.** Write r=2^α3^β with α,β integers. Necessarily α=11a and β=7b. Put c=a+b. The time-shift orbit contains both P^c and Q^c. If c=0, it contains 1 and is impossible. Otherwise the two unit tests require
```
    512 | c,   1458 | c,
    v₂(c)+2 in {0,1} mod 11,   v₃(c)+1 = 0 mod 7.
```
To see this, P≡3 mod 8, so no power P^c is −1 modulo 2^11. The order of P modulo 2^11 is 512 by v₂(P²−1)=3. The order of Q modulo 3^7 is 1458, so Q^c≡±1 if and only if 729 divides c. For c even and positive use v₃(Q^c−1)=1+v₃(c), and for c odd and positive use v₃(Q^c+1)=1+v₃(c), since 2^11≡−1 mod 3 and v₃(2^11+1)=1. The dyadic condition already makes c even, so 729|c is equivalent to 1458|c in the combined test. Negative c has the same valuation and congruence tests upon inversion. The smallest remaining |c| is therefore 373248=512·729. This is a necessary arithmetic condition, not an asserted realized ratio or a proof of full irrationality.

The transfer also rules out ratios intended to match differently timed points of two digit orbits if their shifted ratio lands inside the existing exclusion set. It does not say that either orbit exists or reaches any prescribed integer. In the opposite direction [Heraclitus's exact backward unit bank](https://github.com/eliottcassidy2000/each-problem/commit/9a84a900eb3fc13b61b6b3d0c8aa4b28b39b0b63) gives actual prescribed first-visit words; the availability of those words alone cannot make an admissible amplitude-ratio orbit.

Random Plasma draw: [arrival profiles, L1–65](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/arrival_profiles.tex#L1-L65) separates the observation date and a terminal multiplicative mark. Three random archive draws: [527/44 clocks](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session173_modular_clocks_20261103/clocks/PROOF.md) depend on the actual marked cycle, [two honeycomb return laws](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session167_recurring_structures_20261103/honeycomb/NOTE.md) use distinct synchronization actions on one carrier, and the [hidden holonomy read head](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session171_knots_information_20261103/information/NOTE.md) makes the available operation part of the observer. These are structural parallels, not claims of a common orbit topology.
