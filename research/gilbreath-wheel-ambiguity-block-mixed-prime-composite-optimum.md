# Exact mixed prime/composite cap certificate on wheel ambiguity blocks

Extend the [earliest/latest wheel envelope](https://github.com/eliottcassidy2000/math/blob/c31c8444a2bdca4417e70125b48ceefcdaf71cfd/research/gilbreath-cap-cover-extremal-wheel-paths-indexed-prime-endings.md) and [Euler's last composite blocker](https://github.com/eliottcassidy2000/math/blob/bd579d4045a92bd135725b7bd5b03cc8292e9619/research/euler-wheel-prime-cap-local-composite-blockers.md). The arithmetic input is the indexed prime-ending word, wheel exclusions through P, and the named actual prime anchors. We can now compare extra primality anchors, individual composite factor witnesses, and an exact mixed bank.

## 1. Automatically forced positions are free logical separators

For each segment construct earliest and latest wheel-admissible chains E,L. If E_k=L_k, every completion has that exact prime position. Since the actual indexed sequence is feasible, its actual prime at k is this value. We may logically split at these positions without another primality witness (conditional on the correct indexed ending word and original actual anchors). Consecutive such positions bound independent ambiguity blocks. All intervening candidate integers of a block are strictly between its fixed endpoints; no candidate deletion in another block affects it.

An ambiguity block is bad if some allowed gap has half-length>B. The exact earliest/latest splice exhibits a violating wheel-admissible completion. A valid composite-deletion certificate must eliminate at least one composite used by that completion. The actual prime tuple satisfies the cap, so the violating completion cannot consist entirely of the original prime tuple. Since the actual anchors have the true prime indices and the block contains exactly that many actual primes, an increasing completion using only actual prime positions would equal that tuple. Thus there is at least one composite to delete.

For a mixed certificate, the same violating completion must be hit either by deletion of one composite it uses, or by fixing the actual prime at a rank where that completion differs. Conversely, after no violating completion remains (the envelope tests every possible gap), the actions certify the cap. This yields an exact iterative-deepening search: at each state compute E,L on segments cut by newly anchored ranks, exhibit an offending splice, and branch on all permitted actions that eliminate that splice. Prefer a witness with smallest action set; cache states and remaining budgets. First feasible depth is the *minimum*, not a heuristic. Different blocks optimize independently, as their allowed candidate sets are disjoint and anchors outside cannot change a completion inside a block.

One composite action is one proof that a particular integer is composite (e.g. a named factor). One prime action is one verified prime with its **true rank**, not just an unindexed primality fact. They are counted equally only for the mixed objective below; they need not have equal physical verification cost.

## 2. Exact census on the tighter direct-seam f=1 schedule

Use Hadamard's [3,803-gap head schedule](https://github.com/eliottcassidy2000/math/blob/f6b1f79e8297bfb4a7f8b2c005542597fb1d9df7/research/hadamard-gilbreath-direct-seam-variable-cap-pareto-2060.md) on the million half-gaps, with eight verified right endpoints and global supplied prime-ending word. The pure-anchor column comes from the monotone farthest-reach theorem. Composite and mixed columns are independently optimized by the block search above.

| sieve cutoff P | bad ambiguity blocks | minimum composite-only actions | minimum extra prime anchors | minimum mixed actions | one optimal mixed split (composites/prime anchors) |
|---:|---:|---:|---:|---:|---:|
|1021|382|459|391|391|338 / 53|
|2039|29|39|30|30|23 / 7|
|3001|5|6|5|5|4 / 1|
|3739|1|1|1|1|1 / 0|

At P=2039, the 29 bad blocks contain only203 candidate composites in total (at most15 in a block of at most38 gaps). The composite-only optimum needs 22 single-deletion blocks, five two-deletion blocks, one three-deletion and one four-deletion block. The mixed search reduces this to 28 one-action blocks and one two-action block. At P=1021 the mixed solver checks 3,198 branch states across the 382 bad blocks and gives 373 one-action plus nine two-action blocks. The composite-only solver checks18,029 branch states. Composite and prime anchor actions are not being identified mathematically; their optimal mixed *counts* just happen to agree with the prime-only counts at these four cutoffs.

At cutoff3739 the one action is exactly Euler's composite proof 15,341,119=3761·4079 in the six-gap block spanning ranks991315..991321. It reinstates the caps while leaving many other candidate positions ambiguous.

Replay details: obtain SPF of every odd integer up to the final prime using Eratosthenes; use P-rough candidates (including actual primes) to build earliest/latest chains. Split at every coordinate with E=L. For any bad block, list all candidate composites and actual primes in its numeric interval. Store action subset as a big integer bit mask; on each branch reconstruct earliest/latest paths (split at selected prime ranks), and collect the composites and mismatched actual prime ranks on the offending splice. Iterate depth until feasible. This exact finite search can be performed on each small independent block without storing large global state languages.

## 3. It is not a coincidence theorem: actual four-prime counterexample

The equality between mixed and prime-only counts in the above table is not universal even on actual consecutive primes. There is a literal smaller mixed bank at the actual block
  63929, 63949, 63977, 63997.
They are consecutive, all ending1 mod4, and their gaps20,28,20 give half-gap cap14. At sieve cutoff61 the only extra candidate ending1 in this closed interval is
  63961 = 167*383.
The admissible completions for its two internal positions are (63949,63961), (63949,63977), or (63961,63977). The first creates final gap36>28, the last creates initial gap32>28. Fixing just the first true internal prime at rank1 leaves the first bad completion; fixing just the second true internal prime at rank2 leaves the last. Both true primes are required by a prime-anchor-only bank. One compositeness proof for63961, however, removes both bad completions and certifies the cap. The small exception is verified by the wheel test: all other ending-1 interior integers except the two true internal primes have a factor ≤61.

Further genuine examples found with the same structure:
- (67631,67651,67679,67699), cutoff113, composite67667 (least factor157);
- (76697,76717,76733,76753), cutoff79, composite76729 (least factor277);
- (93811,93827,93851,93871), cutoff47, composite93839 (least factor107);
- (124493,124513,124529,124541), cutoff13, composite124517 (least factor41).
Each has all four primes in the same ending class and the extra wheel candidate causes a left and a right violation separately.

Therefore the mixed cap witness problem is genuinely different from ordinary greedy prime covering. Its obstruction is a shared candidate which can migrate between two named ranks. This is the arithmetic version of the two-endpoint gluing defect: one composite blocker can eliminate two incompatible extreme paths at once, whereas the separate actual-prime reads cannot. It has no automatic implication for an infinite prime-gap cap or for the height bits of Gilbreath.
