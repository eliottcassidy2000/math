# Collatz receipts stored in tournament order, not in Hamilton count

Earlier [growing wedges](../simplex_tournament_mod18_20261205/COLLATZ-ADAPTIVE-TOURNAMENT-WEDGE.md) keep every parity bit and choose a board size from orbit length. [Joint viewpoint receipts](../collatz_joint_viewpoint_tournament_receipts_20261209.md) keep the joint affine relations. Here the order itself is the seed n, the Hamilton total is fixed, and the physical board stores just a pointer to the end of a local descent. This is a different verifier model: it recomputes the intervening dynamics, which is not free, and normally receives the child's certificate separately.

## 1. A two-register macro step with an exact sign

Use the shortcut \(T(x)=x/2\) for even x and \((3x+1)/2\) for odd x. Starting odd, group a maximal run of k odd inputs followed by a maximal run of \(\ell\) even inputs into one packet. If \(n=2^ku-1\), u odd, then the odd run gives \(3^ku-1\) and \(\ell=v_2(3^ku-1)\ge1\). The next odd address is
\[
 m=(3^ku-1)/2^\ell.
\]
Set \(\Delta=2^{k+\ell}-3^k\). Then
\[
 2^\ell(n-m)=\Delta u-(2^\ell-1).
\]
If \(\Delta<0\), the packet strictly ascends. If \(\Delta>0\), the right side is strictly greater than \(-2^\ell\) and is a multiple of \(2^\ell\). Thus it **cannot** ascend. Equality is possible only at the explicit address \(u=(2^\ell-1)/\Delta\), and otherwise it strictly descends. For each k only one \(\ell\) could give equality: \(\ell\) must be the smallest integer with \(2^{k+\ell}>3^k\), since at larger \(\ell\) already \(\Delta>2^\ell-1\). This isolates the additive correction without erasing it. No classification of possible cycles is assumed.

Consequently the exact natural density of strict one-packet descent **among positive odd seeds** is
\[
 \sum_{k\ge1}2^{-k}\,2^{\,1-\lceil k\log_2(3/2)\rceil}
 =0.713725497675891\ldots .
\]
For fixed k, write n as \(2^ku-1\) with u odd. Conditional on k, the requirement on \(\ell\) is one residue of odd u modulo \(2^{\lceil k\log_2(3/2)\rceil}\). The count of tied seeds up to X is \(O(\log X)\), and the tail k>K has upper density \(2^{-K}\), so taking the limit is justified. This is about one particular grouping of moves, not the probability of eventual convergence.

## 2. The child chooses an actual parent ray

The exact endpoint equation is equivalently
\[
 u=(2^\ell m+1)/3^k,\qquad
 2^\ell m\equiv-1\bmod 3^k.
\]
Thus for fixed k and \(\ell\) this is a bijection of specified positive odd arithmetic rays: on the source side the step is \(2^{k+\ell+1}\), and on the child side it is \(2\cdot3^k\). The least positive child produces the least positive source; u is automatically odd. On either side the packet and valuation boundaries are exact, not just consistency checks. In particular there are no odd-packet parents of children divisible by 3.

When \(3\nmid m\), every k≥1 has exactly one permitted \(\ell\)-class modulo \(2\cdot3^{k-1}\), since 2 generates the units modulo \(3^k\): \(v_3(4^j-1)=1+v_3(j)\), and 2 is not 1 modulo 3. Select any positive representative of that class and add positive multiples of the period to obtain arbitrarily large parents. Sufficiently large such parents strictly descend to the same m in one packet. This is actual reverse construction with the child fixed; it does not claim to classify which child is available for an arbitrary seed that has not yet descended.

The source clock and child clock have different moduli, just as the [square-sum reflection orbit](../../../01-canon/theorems/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md) only works when both reflections act on a common named address. Here the two clocks really share u, as opposed to merely giving independent residue tests. This is the arithmetic reason the packet can be handed off.

## 3. An unmarked order-n certificate of fixed Hamilton total 3

For n≥4 put a directed triangle between a transitive prefix of a singletons and a transitive suffix of \(n-3-a\) singletons, all arrows between components pointing forward. The SCC decomposition recovers a, even after forgetting every vertex label. Its Hamilton-path count is exactly 3. In fact these are **all** tournaments of order n with Hamilton count 3: component counts multiply, a nontrivial strong component has at least three paths, and a strong component on at least four vertices has at least four (cut its directed Hamilton cycle), hence cannot have count 3. Thus there are exactly \(n-2\) distinct orders of the triangle in the SCC list.

To encode an odd n, store in a the number of completed packets to the first odd address m<n, if this a lies in 1,...,n-3. Verify by reading n and a from the unmarked board, recomputing these packets, and comparing actual addresses. Then ask only for the child receipt at order m. Repeating accepted certificates strictly lowers order; it cannot loop. Small values are handled by a separate finite base check, e.g. all odds below 15. Even n can simply use n→n/2 without an odd-packet code. The missing global theorem is that an acceptable downward receipt exists at every seed (including seeds whose first landing is outside a proposed admissible set). The checker does not imply that theorem.

Example: 27 first lands below itself at 23 after **15 packets**, taking 59 shortcuts. Its receipt has 15 singletons, the triangle, and 9 singletons. The [older wedge](../simplex_tournament_mod18_20261205/COLLATZ-ADAPTIVE-TOURNAMENT-WEDGE.md) preserves the full 59-bit history in 13 vertices instead. The new board uses 27 vertices to make its order the value, but has neither labels nor a stored copy of the trajectory. The order-15 square-sum chain 8→…→9 can label the 15 stages bijectively if desired; its label permutation is not needed for descent.

A marker can move past a singleton without touching other components. Reverse the three cross-comparisons one at a time. The four-vertex class sequence is \(3\to5\to5\to3\) in Hamilton counts, since either mixed orientation is the strong four-vertex class. In any fixed outer ordinal sum of count Q this is \(3Q\to5Q\to5Q\to3Q\). Once the child's mark has been verified separately, slide the marker and delete n−m singletons to display the child at the correct order. This gives physical moves for the handoff; it is not simply an assertion that one certificate is smaller than the other.

## 4. The fixed-count tape fits a density-one set with a power saving

Let \(\alpha=\log_3 2\) and \(\eta=1-H_2(\alpha)>0\), where \(H_2\) is binary entropy. For n≤X with n≥sqrt(X), consider \(b=\lfloor\log_2 X\rfloor\) shortcut steps. Each parity word of length b occurs on exactly one residue modulo \(2^b\), by the classical [Bernstein–Lagarias parity coding](https://websites.umich.edu/~lagarias/doc/bernstein.pdf). If its number o of odd inputs satisfies \(o\le\lfloor\alpha b\rfloor-1\), its linear part is at most 1/3. Its additive part is no more than \((3/2)^o-1\): deleting even steps can only increase the additive part of that formal affine composition, and iterating the odd map alone gives the stated offset. In particular it is at most \(X^{1-\alpha}\), with \(1-\alpha<1/2\). So for sufficiently large X the endpoint is less than n. The first strict drop from an odd start must occur on an even input, since odd steps rise. At the end of that even run its odd address is still smaller, hence a≤b packets suffice. This includes the case where the kth shortcut lies inside the final even run. For n≥sqrt(X), a≤n−3.

The number of parity words with \(o>\lfloor\alpha b\rfloor-1\) is \(O(2^{b H_2(\alpha)})\) by the binomial entropy tail (the cutoff differs by a constant from \(\alpha b\)). Every residue has at most two seeds up to X. The small-n exclusion costs \(O(\sqrt X)\), so the number of odd seeds without a receipt in this fixed-H=3, order-n format is
\[
 O(X^{\,H_2(\log_3 2)}).
\]
This is a resource theorem for single links, using the standard parity-vector counting mechanism. It says neither that every seed has a short link nor that the density-one set is closed under choosing children. The latter would be an extra global assertion; this proof deliberately does not substitute an average for the same seed recursively.

## Companion results and replay

[The Chan–Pak reader](CHANPAK_READER.md) adds one vertex and reads the order and pointer from a single strong Hamilton total. It also gives the exact fixed-count capacity and the seven-adic rail. [The recursive subtree](RECURSIVE_SUBTREE.md) starts at the accepted root 85 and uses only pointer 1.

The [integer replay](replay.js) checks odd seeds from 3 through 200,001. It finds 71,374 one-packet descents and only one (a>n-3) overflow, at the base seed 3. The largest pointer is 32 at 35,655, reaching 29,405 in 135 shortcuts. It also checks 90 Hamilton totals independently, the triangle-slide pulse, and 1,023 vertices of the recursive subtree. The finite seed range tests the format, not the known numerical frontier.
