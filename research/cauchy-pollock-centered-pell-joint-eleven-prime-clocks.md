# The centered 215 Pollock Pell branch: exact joint eleven-prime exclusion

[Hadamard's positive FCC Pell branch](https://github.com/eliottcassidy2000/math/blob/7ce381bf4831b4dda40b1eade1950582823004b4/research/hadamard-pollock-nonpaired-pell-fcc-outside-affine-atlas.md) starts at (k,L)=(43,157), updates by M=[[241,66],[880,241]], and represents every cube of root 5k in the pinned FCC chart with five distinct positive shifted tetrahedral indices. The paired chart for those roots requires (25k²+5)/6 to be a sum of two squares. This note counts iteration indices excluded by an explicit finite bank of primes 3 mod 4. It does not count natural cube roots or rule out representations outside that paired chart.

[Riemann's six-clock theorem](https://github.com/eliottcassidy2000/math/blob/751516b23d1ff09f090c9d0f8c40e4bca260ccec/research/riemann-pollock-pell-frozen-seven-and-independent-clocks.md) observes the frozen 7 obstruction and four independent extra clocks. The eleven-clock extension tests 7,23,67,107,127,163,347,443,547,683,743. The exact proportion certified non-paired by this bank is

    10220377293750710054652187 / 14302085486036824790925312
    = 71.46074818059856... percent.

These clocks are not independent: one pair shares a live phase, one has disjoint phases on a shared modulus, and the 127 clock can fire only on the 23 phase.

## Exact local phase and lift certificate

Let t be the zero-based iteration index. For each test prime p, the period T below gives M^T≡I mod p; the phase column lists exactly the hit residues t mod T for 25k²+5=0 mod p. The last column is the upper-right entry of (M^T−I)/p mod p. Direct multiplication of the fixed two-by-two matrix gives the table.

| p | T | Hit phases | (M^T−I)_12 / p mod p |
|---:|---:|---|---:|
| 7 | 3 | 1 | 6 |
| 23 | 3 | 0 | 11 |
| 67 | 17 | 0 | 7 |
| 107 | 53 | 21,24 | 7 |
| 127 | 63 | 18,27 | 59 |
| 163 | 41 | 28 | 34 |
| 347 | 173 | 44,135 | 240 |
| 443 | 221 | 68,176 | 292 |
| 547 | 137 | 35,119 | 117 |
| 683 | 341 | 7,97 | 162 |
| 743 | 31 | 1 | 552 |

In all rows the diagonal entries of (M^T−I)/p vanish mod p. Except at 7 the second coordinate L is nonzero at each hit. Adding T·p^j to t therefore changes the next digit of k by the listed entry times L; the result follows by expanding (M^T)^(p^j) mod p^(j+2). The derivative 50k is a unit at every displayed hit, so each deeper digit has one exact choice giving the next valuation layer. For t in a hit phase, the conditional probability of exact valuation j≥1 is (p−1)/p^j, by counting finite periods. Summing over odd j gives p/(p+1). For 7, on t=1 mod 3 the first coordinate is frozen at 47 mod 49 and the valuation is exactly one throughout. Division by 6 does not alter these valuations.

Replay: for each row start at (43,157) mod p. Iterate the displayed recurrence T times, list hits, and check return of the state. Separately iterate M itself T times mod p² and check the diagonal and upper-right statements. Check L at each hit (at 7, L=0 mod 7), and iterate the state at phase 1 once mod 49 to check k=47, L=21. This is finite exact arithmetic on the listed primes; no distribution conjecture is used.

## Combine the clocks on the same iteration parameter

Let B(T,h,p)=h p/[T(p+1)], the exclusion fraction for a clock with h hit phases among T. Work with the complement.

- Group 7,23,127 by t mod 3. Phase 1 fails entirely at 7, phase 2 survives entirely. In phase 0 the 23 survival fraction is 1/24, and the 127 clock has two hit classes out of 21. Their demanding powers are coprime once this base phase has been fixed. The group survival fraction is [1+(1−B(21,2,127))/24]/3 = 33473/96768.
- The 67 and 443 clocks share the base modulus 17. Exactly one 443 phase, 68 mod 221, lies at 0 mod 17 and can overlap the 67 hit; the phase 176 does not. Their group survival is 1−B(17,1,67)−B(221,2,443)+(67/68)(443/444)/221 = 2085047/2224144.
- The 683 and 743 clocks share modulus 31. The two 683 phases reduce to 7 and 4 mod 31, not the phase 1 required by 743, so their obstructions are disjoint. Group survival is 1−B(341,2,683)−B(31,1,743) = 13910575/14461128.
- Multiply those three group survivals by 1−B(T,h,p) for the four remaining singletons (53,2,107),(41,1,163),(173,2,347),(137,2,547). The prime factors of the full periods (including arbitrary valuation precision) are disjoint across these groups. For the limiting fractions, truncate valuations first, apply CRT to those finite periods, then let the precision tend to infinity; the uncounted tails are bounded by the sum of the finitely many geometric tails.

The union can be improved by additional primes. Even an exact determination of this union would not solve Pollock: the branch already has its positive non-paired FCC point for *every* t. It explains why the Pythagorean sum-of-two-squares read misses genuinely positive four-index FCC configurations, whereas the trilinear mark carries them.

Archive ledger: begin with the [residue-tree precision card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md), which keeps local lifts attached to their actual base phase. [October Gold Pell half-step](../05-knowledge/results/gold_pell_collatz_halfstep_20261019.md) motivated distinguishing a return of the state from a return of one observable coordinate; [September arithmetic seams](../05-knowledge/results/arithmetic_seams_20260921_primes.md) records prime-power phase lifting; [November Pell directions](../05-knowledge/results/chanpak_odd_square_spines_20261122/PELL-DIRECTIONS.md) keeps the chosen direction rather than counting a union of unlabeled local rays. These are mechanism parallels, not an additional source of Pell solutions.
