# Every smallest palette in odd residue degree is a translated normal basis

Start from [the fixed-action bank obstruction](https://github.com/eliottcassidy2000/math/blob/71b32b5e4fae96cc431c6ec61c697ab6a3bf08d6/research/frobenius_equivariant_marked_bank_obstruction_and_exact_palettes_20261214.md), [Euler's odd prime-degree construction](https://github.com/eliottcassidy2000/abstract-structures/blob/a844a66fe6a912358a4ae1ac07861ab4715651c7/cards/marked-ray-escape/frobenius-odd-prime-degree-minimal-palette.md), and the [marked-transport atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-path-jet-comparison/2026-12-14-witt-ghosts-and-vertex-marks.md).

Let e>=3 be odd, F=F_(2^e), and phi(x)=x². A palette S of nonzero marks is phi-stable. A length-B decoder chooses B marks, with repetitions, who add to the target digit, and it is equivariant if phi on the digit transports the marks by phi together with one fixed permutation of slots.

**Theorem.** The minimum alphabet size over all such fixed lengths is e+1. Every palette of this size that can serve any fixed-length universal decoder is exactly
```
S = {1} union {y_i+1 : i in Z/eZ}
```
for a rotating normal basis (y_i). Each such palette works equivariantly with B=e banks and a single e-cycle, and hence also for every B>=e by fixed padding slots. No such palette covers all digits for any B<e, even without equivariance. Thus at odd prime degree p one simultaneously minimizes banks and labels; at composite odd e the smallest alphabet needs more banks than the unrestricted minimum (the smallest prime divisor of e).

## Lower bound and rigidity

Every universal palette spans F additively. It has marks of both absolute traces: otherwise all sums of a fixed length have a common trace. Because e is odd, the absolute trace of a mark equals the sum of its full Frobenius orbit (the orbit length divides e and occurs an odd number of times). Each trace-zero orbit therefore contributes a nonempty dependence. Thus |S|>=e+1.

If equality holds, there is only one independent dependence. There must be exactly one trace-zero orbit. There can be only one trace-one orbit, since two trace-one orbits both sum to 1 and their union would give an independent dependence. The two orbit lengths divide e and sum to e+1. Since every proper divisor of odd e is at most e/3, these lengths must be e and 1. The singleton is 1 of trace one. Write the full trace-zero orbit as (x_i); its only nonempty zero sum uses the whole orbit. Then (x_i+1) is a normal basis: a dependence would have even size by taking traces, and its x_i sum would vanish. It must be empty because the full orbit has odd size.

Conversely use the [normal basis theorem](https://doi.org/10.1112/S0024610702003782). For a basis (y_i), the sum of all y_i is the nonzero fixed vector 1. The x_i=y_i+1 have trace zero, span its kernel, and their sole nonempty relation is the full set. Thus the claimed palettes are precisely the rigid minimum forms. The number of distinct palettes is
```
(2^e/e) product_{f | X^e-1, f monic irreducible} (1-2^(-deg f)).
```
In a normal frame, normal generators are exactly the units of the cyclic F2[X]-module F2[X]/(X^e-1) (cyclic coordinate shift acts by X), and e generators in the same orbit give the same palette. For e=3,5,7,9 the counts are 1,3,7,21.

## Equivariant construction at all divisors, including composite degree

Let the bank permutation be the e-cycle. For a digit of Frobenius orbit size d (d|e), its stabilized tuple must be fixed by the d-th power of the joint action. The bank permutation then splits into d cycles of length e/d. Each cycle can contribute the relative trace from F to F_(2^d) of one palette mark, by putting its successive phi^d conjugates around that cycle in the compatible direction.

The d relative traces of the normal basis elements (one per orbit under phi^d) are a normal basis of the subfield, since the disjoint blocks of original basis vectors are independent. Relative trace of 1 is 1, because e/d is odd. Hence the d-cycle decoder sees exactly the same translated-basis palette in degree d (for d=1 the relative-trace image is {0,1}; the actual marks upstairs are still nonzero). To encode an element of absolute trace epsilon, use epsilon copies of the trace-one mark, then express the remaining trace-zero value by a subset of the d trace-zero marks. The subset and its complement encode the same element with opposite length parities. Choose the parity of d-epsilon and pad to d with equal pairs. This picks traces for all d cycles; lift each chosen trace using any palette mark that realizes it. Extend equivariantly from a representative of each digit orbit. For B>e append constant-1 slots, adjusting the input by the parity of the number appended slots.

## Slot price on a smallest palette

At fixed B the exact number of attained digits, forgetting equivariance, is
```
sum over epsilon=0,1 of sum over k<=min(e,B-epsilon), k≡B-epsilon (mod 2), of binomial(e,k).
```
Indeed after removing epsilon copies of 1 and canceling repeats in equal pairs, exactly one of the two complementary subset representations has the required parity. Conversely the right parity and length allow padding. If B<e is odd, encoding zero would require all e trace-zero marks. If B<e is even, encoding 1 would require one copy of 1 and all e trace-zero marks. In particular B=e-1 misses exactly digit 1; that is a width obstruction independent of the permutation model.

Exact XOR/rotation replay checked each divisor of e for e=3,5,7,9,11,13, all relative-trace targets with exactly d sums, and the single missing digit at B=e-1. The construction integrates at each marked digit in the local compiler. It does not realize a permutation of the underlying tournament, prove a global shtuka statement, or select unmarked Chan–Pak counts.
