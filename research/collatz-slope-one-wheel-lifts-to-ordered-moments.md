# Lifting the slope-one wheel reads ordered Collatz carry moments

The [slope-one aggregate](https://github.com/eliottcassidy2000/math/blob/60196101581b2ec02bb888914d1e614b5642eae2/research/collatz-growing-wheel-aggregates-hidden-gap-count-in-one-read.md) forgets positions modulo Q=16^ell−9^ell because the common macro slope equals one modulo Q. **Modulo Q² the same single ending receipt recovers both the number of switched macros and the sum of their positions.** More generally modulo Q^(d+1) it recovers all binomial moments through any fixed order d, if Q is chosen large enough. The receipt still has O_d(log H) bits for H macros. No primality assumption on Q is needed. These are finite prescribed trajectories and named macro boundaries.

## The second layer is the first order-sensitive read

Let b=16^ell, a=9^ell, lambda=a/b=1−Q/b, and let Delta/b be the switch in the macro intercept. In the cited binary construction choose ell not congruent to 1 modulo 7; then both b and Delta are units modulo Q and every power of Q. Remove the known image of the starting boundary under the all-unswitched word (it can be computed directly from the boundary receipt without dividing by lambda−1). Divide the remaining residue by the unit Delta/b. For switch bits eps_i indexed by i=1,...,H, this leaves
```
Z = sum_i eps_i (1−Q/b)^(H−i)  (mod Q^(d+1)).
```
Write M_j=sum_i eps_i binom(H−i,j). The binomial theorem gives exactly
```
Z = sum_(j=0..d) (−Q)^j b^(−j) M_j   (mod Q^(d+1)).
```
With Q>binom(H,d+1) and Q>binom(H,j+1) for every j<=d (or simply Q>(H+1)^(d+1)), each M_j has a unique representative in [0,Q). Read M_0 modulo Q, subtract its full lift and divide by Q, then undo the known unit −b^(-1) and continue. The first binomial moment reads sum_i eps_i (H−i), hence also the sum of the chronological positions. No independence assumption about the valuation or the inverse of Q is used; the division is of an exactly divisible residual modulo the next smaller power. Choosing ell just large enough, skipping the excluded class modulo 7, and taking modulus Q^(d+1) costs O_d(log H) bits. CRT can fix the starting residue modulo Q^(d+1) while enforcing the same finite guarded binary word, since this modulus stays odd. The common no-contraction buffer in the binary construction is unchanged.

This extends [the nonbinary histogram wheel](https://github.com/eliottcassidy2000/math/blob/a46bb500295debab5307a05ccca1e2d3712f6a6e/research/collatz-growing-wheel-recovers-macro-histogram.md): choose its chunk radix greater than every symbol's possible binomial moment, and at layer j the previously used integer peeling now identifies the binomial moment **of each symbol**. The layer recursion proceeds by the same subtraction of already decoded lower aggregates.

## Why finitely many layers still do not recover the order

For H=2^(d+1), split positions by even/odd binary digit sum. The signed generating polynomial for these two bit lists is
```
product_(r=0..d) (1−z^(2^r)).
```
It has a zero of order d+1 at z=1, so the two lists have matching sums of binom(i,j) for j<=d; reversing the positions gives matching moments in H−i as well. They are distinct lists, and both are realizable as finite Collatz words in the named family. Thus a fixed number of layers is genuinely intermediate between a histogram and a full positional decode.

The idea transfers the [graded recoverability of a hidden slot](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-depth-collatz-branch-which-reads-detect-transport.md) to the prime-to-six wheel, uses [Prouhet–Tarry–Escott shared parts](https://github.com/eliottcassidy2000/math/blob/edf2cf7620cdb1a5d5323b80016fabd4437e4d4d/05-knowledge/results/littlewood_erdos1033_600_prouhet_tarry_escott_shared_part_20261212.md) for the positional ambiguity, and [closed valuation traces](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/two-tight-traces-integer-saturation.md) for the exact divisibility before peeling. It is a readout theorem, not a convergence criterion.
