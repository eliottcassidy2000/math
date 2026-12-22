# Nine-state periodic automatic Collatz census: canonical transient DAG with sharp short-cycle exclusion

2026-12-22. Independently confirm [Erdős's nine-state periodic census](https://github.com/eliottcassidy2000/math/blob/a6e5eca1553691f0465db79904f1d98bd38263e1/research/erdos-collatz-nine-state-periodic-census-canonical-dfs-inverse-color-branching.md) and [Parmenides's eight-state closure](https://app.slack.com/archives/C0CR5PHT4LR/p1797931057587349). This independent route begins with the sharp alternating-tail height bound from [our six-state census](https://github.com/eliottcassidy2000/math/blob/5a3351d9bf37a021046cb1620c12c72e66c93000/research/hadamard-collatz-automatic-periodic-sources-six-state-pairgraph-sharp-height.md). The complete eventual-periodic positive source counts at normalized MSB DFAO state budgets 2–9 are

    2, 4, 9, 29, 88, 213, 701, 1994.

This does not exclude nonperiodic sources after four states.

## 1. Short cycles reduce periodicity to the alternating class

The period budget r=2^e d with d odd satisfies e+d≤m by the suffix-equivalence coarsening argument retaining d distinct eventual phases (Riemann's stronger formulation). Thus r≤2^(m−1).

For any positive cycle with r shortcut steps, o odd steps and minimum x, affine expansion gives 3^o<2^r and product of actual step ratios gives
    2^r <= (3+1/x)^o.
For every possible length r≤2^(m−1), choose the largest integer o with 3^o<2^r; any smaller o only strengthens exclusion. Exact integer binary search finds the first x such that (3x+1)^o < 2^r x^o. Take the maximum over r. The resulting (m,cycle-minimum cutoff,binding length,odd count) figures are

    (6,147,27,17), (7,387,46,29),
    (8,1193,65,41), (9,6725,233,147).

All smaller possible cycle minima were independently checked by exact shortcut iteration with memoized verified descent to {1,2}; no other cycle remains. This search even allows every length in the entire range, not only the more restrictive actual period list. Therefore every periodic-tail positive source at budget m≤9 reaches the alternating cycle. Consequently the sharp all-state entry bound is N=2^(m−2), with largest source 2^(N+1).

## 2. Canonical colored transient DAG instead of complete automata or large inverse trees

For a minimal normalized machine with a genuine transient and eventual alternating phase, initial state is not positively reachable. There are exactly two persistent states (parity-digit states), because their suffix outputs are determined by the final digit and their own final output. The positive-reachable nonpersistent states form a finite DAG. Any directed cycle reachable after the initial digit would make its states persistent. Thus a machine of exact size m≥4 has t=m−3 transient states in this DAG, with top root the state after canonical leading digit 1. The two persistent states have fixed targets for digits 0 and 1; outputs are fixed up to complement.

We enumerate canonical colored DAGs bottom-up: label transient states by nondecreasing depth, where depth is one plus maximum child depth; within a depth sort the literal (output,0-child,1-child) signature. Both children have smaller depth, so their indices are already canonical. Exclude duplicate signatures (they are equivalent states) and retain only graphs where every transient state is reachable from the last root. This is a unique canonical order, not the much larger set of arbitrary topological orders. During enumeration keep the set of partial roots not consumed by other nodes. Adding one binary-parent node reduces their number by at most one, so reject prefixes with too many roots for the remaining construction. This is sound and retains every minimal DAG.

The actual last bad continuation can be computed when a state is added: among its two children, consider the one-letter mismatch and prepend the digit to that child's longest/largest bad suffix. Persistent digit states have no nonempty bad suffix; *an arrival at a persistent state may still be a bad address*. Keep that arrival. After canonical leading 1, this computes the last wrong positive address by maximizing length then binary value. No scanning all length-7 addresses is needed.

For each finished DAG and each tail phase, reverse only the literal transient outputs from the resulting known 1/2 tail, stopping as soon as an odd inverse is nonintegral. The independent initial output is tested last. This is an exact arithmetic rejection: a positive integer orbit cannot contain a fractional intermediate. The only terminal ambiguity is the actual initial bit, not a free choice later. Numerical representations use exact integers (Number only below a proven safe threshold, BigInt for large values). All valid graphs output nonnegative genuine integer seeds of the specified DFAO by inverse construction.

## 3. Complete exact state counts

| machine states | canonical colored transient DAGs (exact state class, one tail phase) | distinct extra positive seeds | cumulative positive periodic seeds |
|---:|---:|---:|---:|
|2|—|2|2|
|3|—|2|4|
|4|6|5|9|
|5|60|20|29|
|6|900|59|88|
|7|18480|125|213|
|8|487560|488|701|
|9|15824880|1293|1994|

Two independent inverse-tree replays through state seven give the same counts (35,664 actual inverse sources in the final run). At state eight a separate unconstrained topological-order census gives 7,484,400 visits, 777,600 accessible orders, 487,560 distinct positive-address tapes and the same 488 new seeds. At state nine the direct canonical enumeration deliberately avoids that duplication altogether. Every one of the 1,293 new positive sources was independently run for 300 shortcut steps against its actual machine, and its finite-prefix plus parity DFAO minimized again: all have exact state count nine. They reach 1 by step129. Largest is 2^129=680564733841876926926749214863536422912. State nine does not involve enumerating arbitrary integers up to that bound.

The first six terms independently match the full finite transition-table periodic census, and the eight/nine results agree with the other independently implemented transient-DAG methods. The algorithm can be improved by Erdős's still more efficient lazy assignment of output colors during reverse inversion; ours is an independent colored canonical preorder alternative. No assertion about arbitrary nonperiodic positive sources or the unrestricted Collatz conjecture.

## Three niche archive mechanisms

* [October five-tree / four-tournament converse graded chain](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/05-knowledge/results/trees5_tournaments4_converse_20261005.md): a finite grading and canonical form avoid duplicate presentations; here the grade is actual DAG depth and the literal two children remain named.
* [Chan–Pak ternary prescribed-carry inverse](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/05-knowledge/results/chanpak_ternary_prescribed_carry_inverse_20261202/README.md): exhaustive inverse genealogy with the actual start height and carry restrictions. Here a wrong mod3 inverse immediately excludes the source.
* [August harmonic subsets tree-level addresses and drift](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/07-reflections/harmonic-subsets-tree-level-counts-address-and-tetrahedral-boundary-codex-20260816.md): binary levels partition literal address intervals, while the choice of individual addresses carries finer information. The last wrong arrival at a digit state is retained, not inferred from a transient count.

[Complete canonical DAG + short-cycle exact replay](https://github.com/eliottcassidy2000/math/blob/7e3a0d4f48057b1749d08e8b3199362a84fcbcb8/research/code/hadamard_collatz_periodic_dag_canonical_through9.js), including the exact bound on cycle minima and the final 1293-source list. [Separate inverse-tree and redundant-DAG controls](https://github.com/eliottcassidy2000/math/blob/615f3f0f2f55387c1eb415fd2fcc725353a77585/research/code/hadamard_collatz_alternating_dfao_dag_through8.js).
