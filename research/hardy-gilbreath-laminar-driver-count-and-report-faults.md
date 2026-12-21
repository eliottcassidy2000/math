# Exact driver count from overlapping dyadic reports, with announced error budget

[Euler's anytime lane certificate](https://github.com/eliottcassidy2000/math/blob/a0e916e5cdcc4b69c105fa0f6e527af5bc16dba3/research/euler-gilbreath-sparse-height-anytime-lane-certificate.md) starts with disjoint aligned dyadic blocks and refines them monotonically. One can keep all previously read blocks, including overlapping coarse and fine reports, without double-paying any driver. The entire guaranteed count is exact, even with arbitrary misreported **block** parities up to a specified number. This is not a fault model for the physical raw prime labels: one change there can alter many block reports.

## Clean reports: exclusive regions

Let x be any binary driver word after a trusted reset. A reported bit b_I is the XOR on a named aligned dyadic interval I. The entire measured collection is laminar: any two such intervals are disjoint or one contains the other. Make a forest whose children of I are its maximal proper measured subintervals. The exclusive region U_I=I minus the union of its children may be disconnected or empty. Its forced parity is
```
p_I = b_I XOR (XOR over children J of b_J).
```
The exclusive regions for all the measured nodes are pairwise disjoint, and they partition the union of measured sites. Moreover these are equivalent constraints: invert the displayed identity upward through the forest to recover each measured parity. Thus the reports are consistent iff every empty exclusive region has p_I=0. If consistent, the exact least number of ones is the count of p_I=1. A minimizer puts exactly one 1 in each odd region and none elsewhere. For nonnegative per-site weights, put that one at the cheapest site in the region.

For example, an even root report and a left-child parity of one force *two* ones, not just the one from the left report: the exclusive part of the root is odd. Add a measured node inside an existing region and it splits that exclusive region in two, while any previously queried nodes adopted as children retain their own regions. The guaranteed minimum increases by 0 or 2, never decreases. Add a new root that contains old roots and the newly covered part can pay 0 or 1. This explains exactly what information is retained by a partial refinement even when the other child was not read or when reports from several passes overlap.

## Wrong block reports

For each measured node let f_I be 1 if that reported bit is wrong. The exclusive region then has true parity p_I XOR f_I XOR (XOR over children J of f_J). An empty odd region is forbidden, and a nonempty odd region contributes 1 (or its cheapest weight). Thus the question is to minimize the sum of these local costs over choices with sum f_I<=E. At a node keep an array indexed by f_I and the exact number of faults in its subtree. When merging children, keep their XOR of f_J as one extra accumulator and convolve their fault totals by min-plus addition. Add the local region cost only after all children are merged. Finally combine roots, then minimize over totals at most E. The resulting lower bound is attained: the minimizing correction gives a consistent system and a one-per-odd-region realization. If there is no feasible correction, the stated fault budget cannot account for the reports.

For M measured intervals, this takes O(M(E+1)^2) arithmetic operations after the inclusion forest and region minimum weights are built; the clean unit-cost case needs only one pass over that forest. Verified against brute enumeration of every binary driver word on eight sites for 9,600 generated weighted or inconsistent report/budget cases. This is a laminar-height handoff: if the resulting count is at least U−1 for a separately certified incoming cap U and binary suffix, the local fold reaches {0,1}. No inference about future primes or about acquisition cost for these block XORs is made.

## Independent audit of the aligned height and parity data

Also independently regenerated the five reset depths and mark counts in [Kaczynski's aligned certificate](https://github.com/eliottcassidy2000/math/blob/dd0ba9656f39c6bb398e52155df850e3ef944ad5/research/gilbreath-aligned-recursive-sparse-height-and-parity-certificate-million-prefix.md). Using a sieve, exact parity jumps, greedy interval hitting and bit-plane counts through 512 rows after each calculated reset, got the identical table:
```
prefix    computed reset    named height bits    last unresolved endpoint (0-based)
1048576   415755            2910                 415948
415949    165295            2910                 165461
165462    66087             2910                 66255
66256     26798             2908                 26972
26973     11170             2899                 11326
```
The early 11,327 half-gaps passed direct integer leading-wall computation. In this audit, the true binary row 146, separately checked on the finite genuine prefix, allows generating the *values of the selected observations* at later marked addresses. It is not the reset submitted to the verifier. The new laminar count theorem does not reduce the stated 14,537 height-bit total or remove the global cap and raw parity hypotheses.
