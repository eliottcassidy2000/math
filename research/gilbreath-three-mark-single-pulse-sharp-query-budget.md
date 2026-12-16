# Three Gilbreath marks can hide a pulse at almost every address

The [all-scale sparse counterexamples](https://github.com/eliottcassidy2000/math/blob/0b66e96af18f59ac2e816ee617e3cb086ac61b66/research/gilbreath-three-marks-all-scales-minimal-sparse-counterexamples.md) find one hidden address at every nondyadic scale. In the single-pulse model the entire invisible support, and the exact price of finding it with direct reads, can be counted.

There are 3s+1 half-gap addresses indexed 0,...,3s. The fixed marks are a_0=a_(3s)=A and (D^s a)_s=0, where D takes adjacent absolute differences. Let the row be constant or differ from A at one unknown address by an arbitrary positive amplitude T. Define u⊑v to mean that all set bits of u are set in v. The set of single pulses that leave the three marks unchanged but make the apex nonzero is exactly
```
H_s = { j : 0<j<3s, j⊑3s, and not(s≤j≤2s and (j−s)⊑s) }.
```
The proof is exact: translate by A and divide the first difference by T. From that point on the pulse row is binary and absolute difference is XOR. The two observed differences are the Pascal coefficients binom(s,j−s) and binom(3s,j), with zero outside the relevant cone. Lucas's rule gives the displayed condition, and the positive apex, when present, is T.

**Exact direct-query budget:** the minimum worst-case number of additional coordinate reads to distinguish a nonzero apex from a zero apex in this model is |H_s|. Querying those sites suffices. On the constant transcript, any missed site of H_s can instead hold a pulse with all existing reads, including the three original ones, unchanged. Thus even adaptive coordinate queries must inspect all of H_s on that transcript. The obstruction also survives every prime wheel: for fixed s choose A divisible by all primes up to 3s+2, with T any positive multiple of A; all offset residues are then equal at those primes and larger primes cannot be exhausted. This is a local admissibility argument, not consecutive-prime realization.

## Two exact infinite families

1. Put s=(4^m−1)/3, m≥1. Then 3s=4^m−1 has all 2m lower bits set, so every position is visible to the apex. The center observes just 2^m positions (s has m alternating set bits). After removing the two endpoints the number of undetected apex-changing addresses is
```
|H_s| = 4^m − 2 − 2^m.
```
As m grows this is all but O(√s) of the interior coordinates. For s=21 it is 54 of the 62 interior positions; for s=85 it is 238 of 254.
2. Put s=2^m−1, m≥2. Then 3s=2^(m+1)+(2^m−3) has m set bits, and its supported indices lie strictly outside [s,2s]. Neither the middle cone nor the endpoint observations constrain the rest of this support. Hence |H_s|=2^m−2=s−1.

At a dyadic s all four apex support positions are either endpoint or visible in the center, so H_s is empty, agreeing with the need for more than one changed site in the source proof. One permitted combined parity read of the normalized binary indicators on H_s would suffice in the promised single-pulse class; the large lower bound is for separate coordinate access, not arbitrary measurements or general integer tapes.

Archive connections: [the 7–21–63 square-sum ladder](https://github.com/eliottcassidy2000/math/blob/a8fdec297afd470957f998b6be5a756c64a09c85/research/collatz-7-21-63-square-sum-and-hamiltonian-ladders.md) makes 21 an exact pair sum rather than a Pascal exponent; [the Sudoku stack tester](https://github.com/eliottcassidy2000/math/blob/ae9ae8918e5037bc79f838022b224c5a9336ba86/research/sudoku-tournament-64-seam-seven-state-and-binary-rank.md) distinguishes named local reads from a pooled measurement; the [Gilbreath blocking-set card](https://github.com/eliottcassidy2000/abstract-structures/blob/90a3e2975911e6ad2cd2d038240f41580b8c022a/concepts/guarded-computation/prime-wheel-affine-blocking-set.md) explains the different task of ruling out a whole wheel phase.
