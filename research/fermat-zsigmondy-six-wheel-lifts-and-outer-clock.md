# Zsigmondy at six: fresh primes, deeper lifts, and two six-state clocks

19 December 2026. An exact arithmetic comparison with the [six-hole wheel and outer S6 lift](https://github.com/eliottcassidy2000/math/blob/ebef2e42b148a9620015a654cb3b10fff1115650/research/fermat-six-hole-wheel-outer-s6-two-register-lift.md).

## Two kinds of novelty in the actual block

The old holes are x5=18,540,485 and x7=18,540,487, of valuations v5(x5)=v7(x7)=1. The four new holes split exactly:
- 18,540,475=x5−2·5 has v5=2, and 18,540,473=x7−2·7 has v7=2.
- 18,540,467 and 18,540,469 have new least-divisor names 11 and 101, neither of which divides either old hole.

So the jump adds two fresh least-divisor names **and two deeper lifts of existing names**, with zero payment. The common shift parameter is visible in both pairs. For Xp(k)=xp−kp,
    v5(X5(k)) ≥ j and v7(X7(k)) ≥ j
iff
    k ≡ 3708097 (mod 5^(j−1)), k ≡ 2648641 (mod 7^(j−1)).
This is one CRT class mod 35^(j−1). The least nonnegative representatives for depths 2,3,4 are respectively 2,1122,39097 (mod 35,1225,42875). These are statements about the two marked integers, not an assertion that the higher shifts occur in consecutive-prime blocks.

## Zsigmondy separates those two kinds of novelty

For base 2, a prime divisor is primitive at exponent n precisely when the order of 2 modulo that prime is n. At six, 2^6−1=63=3²·7: 3 first appears at exponent 2 and 7 at exponent 3. The layer Φ₆(2)=3 adds exactly one valuation at the old prime 3, and no fresh prime. The six-step order is real modulo 9: 2,4,8,7,5,1; reduction to mod 3 leaves only order 2. In general for odd p and d=ord_p(2), the binomial lifting identity gives v_p(2^(dm)−1)=v_p(2^d−1)+v_p(m). Thus only the p-part of the order can grow at an old prime. This is the arithmetic explanation of the classical [primitive-divisor exception](https://www.cslib.io/cslib-frontier/CslibFrontier/Foundations/NumberTheory/ZsigmondyWolstenholmeAndPepinKorselt.html), not a statement that the same recurrence governs the prime wheel. In fact the wheel has both kinds of novelty, whereas Φ₆ has only the second.

For Fermat rungs F_n=Φ_(2^(n+1))(2), every prime divisor has order exactly 2^(n+1), directly from 2^(2^n)=−1 mod p. Old odd primes cannot supply a missing factor of two by lifting. This guarantees fresh *names* from rung to rung, not two distinct names on a single rung, so it cannot prove compositeness on its own.

## A literal S6 outer match of the two arithmetic clocks

On the six units mod 9, multiplication by 2 is a 6-cycle. Make a second six-state set as the disjoint union of
- the three sign classes of nonzero residues mod 7 (multiplication by 2 cycles them);
- the two nonzero residues mod 3 (multiplication by 2 swaps them);
- one fixed mark.

Its generator has type (3)(2)(1). These are the *two* order-six conjugacy classes of S6. The cube of a 6-cycle is a triple transposition; the cube of type (3)(2)(1) is an ordinary transposition. Since the [outer automorphism](https://math.stanford.edu/~vakil/files/sixjan2308.pdf) exchanges those involution classes, it exchanges these two clocks up to relabeling. Equivalently the 2- and 3-motions occupy the same six states in the first, and separate supports in the second. They are not isomorphic as marked C6-sets (one is transitive, the other has three orbits). This supplies a precise outer comparison, not a tower evolution or a proof about Collatz, Gilbreath or the number of Fermat primes.

Archive cross-reads: [marked 63 paths](https://github.com/eliottcassidy2000/math/blob/f269760db473b7b86fad1edb769ba7021eb509a5/05-knowledge/results/zsigmondy_two_way_clock_marked_63_paths_20261208.md), [7–21–63 Collatz ladder](https://github.com/eliottcassidy2000/math/blob/f269760db473b7b86fad1edb769ba7021eb509a5/research/collatz-7-21-63-square-sum-zsigmondy-chan-pak-ladder.md), [prime-power clock geometry](https://github.com/eliottcassidy2000/math/blob/f269760db473b7b86fad1edb769ba7021eb509a5/05-knowledge/results/zsigmondy_clock_geometry_natural_numbers_20261209.md).
