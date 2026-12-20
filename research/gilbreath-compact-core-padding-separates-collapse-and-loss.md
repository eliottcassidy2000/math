# A sparse controlled core forces growing deletion loss at near-linear span

The [collapse-budget theorem](https://github.com/eliottcassidy2000/math/commit/e1d08bae2ba07ef6a72f2571fc64ff991e3cbad5) rules out making a positive fraction of compact guards do CRT collapse at every protected wheel. Instead put **all** the collapse in a core of \(O(\log R)\) guards. The remaining fixed-scale guards keep seven distinct residues at every protected prime. They avoid just the two controlled residues and cannot undo anything the core already forces.

There are \(R\) disjoint strict seven-site guards in span \(O(R(\log R)^7)\) for which all masks are admissible but any all-prime full-union admissible subbank must remove
\[
 \Omega\!\left(\frac{\log R\,\log\log\log R}{(\log\log R)^2}\right)
\]
guards. In the same examples deleting \(O(\log R\,\log\log\log R/(\log\log R)^2)\) suffices. The \(7\) in the span is the established [order for translations of the fixed seven-site prototype](https://github.com/eliottcassidy2000/math/commit/1e9055201124eaad661b68f31dc8b41569fdf492); this claim does not optimize over independently scaled guard families.

## Keep a small high-loss core

Take \(s=\lfloor c\log R\rfloor\) for a sufficiently small absolute \(c>0\). Use [Euler's sharp-loss seven-site core](https://github.com/eliottcassidy2000/math/commit/55162da9dc928ac44fe9f59ce654975c9e6b81d2) with \(s\) names, and call the primes carrying distinct controllers the protected primes. They occupy one interval \([x,2x]\) with \(x=\lfloor s\log\log s/(100\log s)\rfloor\), and number \(N\asymp s\log\log s/(\log s)^2\). Use its local prescribing chart with modulus \(Q=\prod_{p\le14s}p\): prescribe zero start and scale at every unprotected prime up to \(14s\), without changing the prescribed charts at protected primes. Positive scale lifts \(\le Q\) and appropriately spaced start lifts place the entire core in \(O(sQ)=o(R)\) by Chebyshev and the choice of \(c\).

At a protected prime only that prime's controller hits either 0 or 1. All ordinary residues have the original balanced fibers. The inherited lower-bound proof is purely about these prime-to-name assignments: deleting fewer than \(N/2\) core names leaves a protected prime at which the remaining core **full union** covers the wheel. No guards outside the core can reverse a coverage. Removing all \(N\) controllers, on the other hand, gives a common hole at each protected prime.

## Pad by fixed-scale guards without filling the protected holes

Use the same seven-site prototype with common scale 210 for every padding guard. Let their candidate starts run across an interval of length \(X=C R(\log R)^7\) beyond the core, excluding a fixed endpoint margin if needed. Up to \(14s\), require each full padding guard to avoid both 0 and 1 at protected primes, and to avoid zero at unprotected primes. At \(p=2,3,5,7\) this excludes one start residue; at any other unprotected prime it excludes at most seven; at a protected prime it excludes at most fourteen. For large \(R\), all protected \(p>28\). These are periodic constraints modulo \(Q\). Their density is \(\gg(\log(14s))^{-7}\) by Mertens: the extra ratio at protected primes is \(\prod_{p\in[x,2x]}(1-O(1/p))\gg1\). Since \(Q=o(R)\), taking whole periods retains \(\gg X/(\log(14s))^7\) starts.

For \(14s<p\le7R\), at least \(p-7s\) residues are omitted by the entire core. Choose one that destroys the fewest remaining padding starts. Each start hits at most seven candidate holes, so the fraction destroyed is at most \(7/(p-7s)\). The resulting product of retained fractions is
\[
 \prod_{14s<p\le7R}\left(1-\frac7{p-7s}\right)
 \gg \left(\frac{\log(14s)}{\log(7R)}\right)^7 .
\]
Indeed the logarithm differs from that of the usual \(\prod(1-7/p)\) by \(O(\sum_{n>14s}s/n^2)=O(1)\). Primes greater than \(7R\) cannot be covered by \(R\) seven-site unions. For \(C\) sufficiently large, the \(\gg X/(\log R)^7\) surviving starts contain \(R-s\) starts with pairwise separation more than \(12\cdot210\), by greedy interval packing.

At unprotected primes the entire padded union has the chosen holes. At a protected prime an original mask misses at least one of 0 and 1, and the padding touches neither. The same protection ensures that after removing all the controllers the full union is globally admissible. Together with the core's necessary deletion count this proves the two-sided order above. Almost all guards have *no collapse* at any protected prime, exactly as required by the compact collapse budget.

## Atlas transfers

- [Guarded ternary allocation](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) puts the invertibility burden on sparse marked separators. Here protected wheel exclusions are sparse; ordinary padding need not carry the core's scale register.
- [Matched cuts in the thirteen-wheel bank](https://github.com/eliottcassidy2000/math/commit/9458aa4bab40418d098a4f7c77747568b119f0f5) distinguish two legal pieces from compatibility of their union. Here the padding can be banked economically only after carrying the core's reserved holes.
- [Marked Toda seam elimination](https://github.com/eliottcassidy2000/math/commit/fcfb3abe6798d75e061c01ddf9f88e1b94e99555) reads the obstruction in a fixed core frame before processing its exterior. Here coverage by the core is monotone under adding padding, while admissibility is protected by the same marked residues.

No prime tuple realization or claim about an optimal compact loss follows.
