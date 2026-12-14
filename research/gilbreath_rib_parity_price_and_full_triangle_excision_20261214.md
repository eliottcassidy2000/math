# A sharp parity-price tag for a Gilbreath rib

Let \(D\) be adjacent absolute difference, and let a positive half-gap word \(g_0,\ldots,g_{t-1}\) consist of positive multiples of \(m\). Put an exterior seed at its left. The boundary of the resulting triangle is a rib; its depth-j cell has one parent on that rib and one on the inner left edge. For a largest-parent spine that stays on the rib down to the seed, the budget spent is exactly
\[
\sum_{j=0}^{t-1} C_j,\qquad C_j=(D^j g)_0.
\]
This uses the [exact sibling budget](https://github.com/eliottcassidy2000/math/commit/755cf68f7ec813074a7fdd94e805545e9febfdf1). It is the staying cost; a spine that turns off the rib is not assigned that same charge.

## An exact minimal charge for the observed bit word

Read the \(t\) top parities \(b_i=(g_i/m)\bmod2\), or equivalently read the \(t\) marked inner-edge bits
\[
\rho_j=(C_j/m)\bmod2
       =\sum_{i=0}^{j}\binom ji b_i\bmod2 .
\]
They are related by an invertible triangular Pascal matrix. **Among all positive multiple-of-\(m\) input words with those parities, the least possible staying cost is exactly**
\[
m\left(2-\rho_0+\sum_{j=1}^{t-1}\rho_j\right).
\]
At depth zero the positive integer \(C_0/m\) costs at least 1 on the odd rail and 2 on the even rail. Each later edge height costs at least its bit. To attain every one of these bounds simultaneously, set \(g_i/m=1\) on odd top bits and 2 on even ones. After one fold the whole inner row is in \(\{0,1\}\), and every later fold is XOR. An exterior seed larger than the resulting sum ensures the chosen rib wins strictly for the entire marked segment (and can be chosen in any prescribed residue modulo m). Thus the formula is the best possible bound from these bits and positivity; it is not a claim that the actual primes attain or have the same distribution as this palette.

Consequently there are exactly
\[
\sum_{k\le \lfloor H/m\rfloor-1}\binom{t-1}{k}
+\sum_{k\le \lfloor H/m\rfloor-2}\binom{t-1}{k}
\]
bit addresses that can support a staying spine of budget H in the positive-multiple model (out-of-range terms are zero). The left/right tests use the *same* top bits: reverse their order for the right rib before applying Pascal. One must not combine their parity costs as independent allowances.

If the first seam joins rib heights L and R, its own charge is \(\min(L,R)\) and its height is \(|L-R|\). After paying that first charge, the appropriate one-sided bit tag lower-bounds what a spine that stays to the corresponding outside seed must still pay. In particular, if both ribs exceed H, the seam is already impassable for a budget-H spine; no choice of signs or overlap of contacts repairs it.

## A full-cone excision and a spillover rule

For the [isolated unit runs](https://github.com/eliottcassidy2000/math/commit/31c59ed25a856f91df5d54f5410f571f0104bf69), take H below the modular floor of both exterior top seeds and below m. Every adjacent pair in the extended word (left exterior, inner word, right exterior) then consists of two heights >H. At depth one its difference is at most U−(H+1) for any ambient integer cap U; all descendants wholly supported in the extended word preserve that upper cap. Thus the **entire positive-depth triangle** is excluded, including the interior that could otherwise remain after [rib-only excision](https://github.com/eliottcassidy2000/math/commit/65b44eb8db9eb925ac12493a3b52c62600eb57fe). The argument uses only the two exterior seeds and positive inner multiples, and does not need deeper sibling comparisons.

The last comparison still gives a useful restriction in an ambient cone extending well outside the run. A terminal raw leaf with \(g_i\le U\) cannot host a budget-H largest-parent spine if each adjacent raw gap available inside that cone exceeds \(g_i-(U-H)\). In particular a near-cap spine cannot terminate at any strictly interior raw gap of the marked run: either last sibling is still in the extended word and exceeds H. The two exterior endpoint gaps are different: an ambient cone can approach them using the other side, outside the marked word. This identifies the precise leakage to check next, rather than asserting that every prime-3 spine hits an excluded patch.
