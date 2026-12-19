# Carry stacks grow faster than every fixed geometric ratio

Combine [Shannon's compatible cut cylinders](https://github.com/eliottcassidy2000/abstract-structures/commit/437fe81bf576441ee1d9a5f63144941568ccb452) with the [dyadic Subspace Theorem estimate](https://github.com/eliottcassidy2000/math/commit/b4a35b7feed001ec78ed42ba69f80a6068640008). These are two readings of the same dyadic near return: shortest widths compare cuts globally, whereas same-cell cohabitation forces a near return on the difference of their levels.

Write α=(√5−1)/2. A level h occurs when the finest-cell address has r≡floor((2^h−1)α) modulo 2^h. Shannon shows cohabitation of levels h and h+d implies ||(2^d−1)α||<2^(−h). The return bound gives, for every ε>0, ||(2^d−1)α||≥c_ε 2^(−εd) for all d≥1. Consequently h<εd+log₂(1/c_ε). Taking ε=1/(2B) shows that once h exceeds a fixed threshold H_B, any next occupied layer is at least B h, for any prescribed B>1. Neither level has to be consecutive in the full sequence of available layers.

An address with at least m occupied marks therefore has some mark of level at least c_B B^m for a constant c_B>0: at most H_B lower or equal marks precede the geometric ladder. Each level has Haar probability 2^(−h), so summing the high-level possibilities proves
```
P(stack size ≥m) ≤ 2^(1−c_B B^m)       for every fixed B>1,
```
uniformly in truncation. In a strip of depth H, the maximum stack size is at most H_B+O(1)+log_B H; since B is arbitrary this is o(log H). These bounds are not effective in H_B, and neither establishes unbounded stack size. Shannon's explicit geometric estimate remains useful at finite depth.

This is a statement about binary addresses, not about actual consecutive primes. It needs the common-prefix implication from the marked geometry: a model with only the individual cut probabilities 2^(−h) does not imply this near-return inequality.