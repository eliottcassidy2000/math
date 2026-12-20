# Exact sampled-depth sharpness and the nondyadic existence criterion

[Shannon’s prescribed-depth dimension law](https://github.com/eliottcassidy2000/math/commit/ee952ed8c5d951084f90c8cabeb94ee1c1d217e5) leaves open whether dimension-zero sampled sets can contain genuinely nondyadic sharp masses. For the same finite system of compact separated two-lobe fixtures, one can characterize the exact leading coefficient, not just its order.

Let \(D=\{B_1<B_2<\cdots\}\), and let \(m_j\) be the first-lobe mass in fixture \(j\), in the common global metric coordinate with the fixed dyadic parents. There exists a single binary register extending the prescribed prefixes and sharp along all large \(B\in D\) **if and only if**
\[
 2^B\max_j\|2^Bm_j\|_{\mathbb R/\mathbb Z}\longrightarrow0
 \qquad(B\in D).
\]
Moreover a sharp vector with every coordinate nondyadic exists in any admissible open parameter box exactly when
\[
 \limsup_i (B_{i+1}-2B_i)=+\infty .
\]
When it exists, there are continuum many such vectors, including cases in which their Hausdorff dimension is zero. “Sharp” here means the exact leading entropy coefficient, not the bound of the right order up to constants.

## Recover the ordinary leading cost *and* the compulsory bridge cost

Write \(N=2^B\). [The fair-prefix criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/25120593226ba73fb45000941b60c8ecb66c3465/abstract-concepts/erdos935-nested-register-forced-prefix-masses.md) makes all labels have metric mass \(1/N\) for a register sharp on an infinite subsequence. In a fixture, split every cell meeting both lobes into its two parts. By the relative-entropy variance argument in [Lagrange’s compact-gap obstruction](https://github.com/eliottcassidy2000/math/commit/4a826b45c03bc0a0176519f6af9c6df92c128546), the difference between the original pooled loss and the sum of the split losses is at least a fixed positive constant times the metric mass of the smaller part. This is a **join penalty**, not just a bound on the full loss: the log-sum identity expresses it as weighted divergence of both part averages from the single pooled average. The two parts have compact separated distance supports. Uniform separation of their averaged profiles follows directly: \(R(vt)\) is strictly increasing in \(v\); equality of their normalized averages would force equality of their scalar normalizers by evaluating at \(t=0\), and then contradict strict separation of the unnormalized averages for \(t>0\). Compactness gives a uniform separation.

Discard each smaller part after splitting. Distinct fixtures have disjoint prescribed parents, so all join charges add. Let \(r_B\) be the total discarded metric mass. The original loss is at least the retained-bank pooling loss **plus** \(c r_B\), even if one of the original labels was a default (ignoring its read only increases loss). Sharpness already implies \(r_B=O(N^{-2})\). The retained bank alone pays
\[
 (1-o(1))\,S^3/(12N^2).
\]
For this last bound use the [arbitrary-label localization proof](https://github.com/eliottcassidy2000/math/commit/29633edd7f009cb369ba14d36719e02b08bed10b) on a fixed compact interval in the metric interior. Its Jensen lower bound uses only the mass of the retained cells, not a charge for unassigned mass. Here the total unassigned mass created by trimming the lobes is \(O(N^{-2})\). Variance trimming of the retained cells costs another \(o(1)\) on that compact, so the same bound with the compact metric mass holds. Let the compact exhaust the range to recover the full coefficient. This argument also handles a default profile by considering its restriction only on compacts.

Since the original coefficient is sharp, the additive bridge charge is now forced to be \(o(N^{-2})\), not merely \(O(N^{-2})\). Rounding each fixture’s lobe pieces to \(0\) or \(1/N\) gives \(r_B\ge N^{-1}\|N m_j\|\) for every \(j\), proving necessity. For sufficiency use the [concatenated-lobe register](https://github.com/eliottcassidy2000/math/commit/6cf985e8d5c716da35dff6abd59733f721a38fa4). Each fixture contributes at most one exceptional cell, with loss beyond its split pieces \(O(N^{-1}\|Nm_j\|)=o(N^{-2})\). The finitely many seams leave the leading ordinary cost unchanged.

## Exact digit growth criterion

For nondyadic \(m\), the sharpness condition is equivalent to the existence of integers \(e_i\to\infty\) such that the binary digits on \([B_i+1,2B_i+e_i]\) are constant, separately for each \(i\). If the gaps \(B_{i+1}-2B_i\) are bounded above, all these intervals eventually overlap consecutively; the tail is constant, a contradiction. Conversely, if those gaps are unbounded, select infinitely many indices \(i_k\) with \(B_{i_k+1}-2B_{i_k}\ge k+1\). Choose nondecreasing \(e_i\to\infty\) slowly enough that \(e_{i_k}\le k\). At each selected index, all earlier extended intervals end by \(B_{i_k+1}\) and every later one begins afterwards. Allow a bit switch at that boundary and nowhere else after the initial prescribed word. Infinitely many actual switches make the coordinate nondyadic and every required block remains constant. For continuum many choices, force switches at every other chosen boundary and make the rest independent. Do this below an arbitrary initial word in every coordinate.

For example, take sampled bands \([b_i,b_i^2]\) and set \(b_{i+1}=2b_i^2+i\). The liminf free-digit density is zero at the ends of extended bands, yet the gaps between those bands exceed their doubled-end threshold by \(i\); thus there are nondyadic sharp parameters in the dimension-zero case. In contrast \(D=\{2^i\}\) has adjacent dyadic blocks with no extra gap: alternating the block digits can give the optimal **order**, but the exact sharp coefficient forces a dyadic parameter.

The two conditions distinguish a marked first hit from its terminal bound, as in the [Collatz endpoint register](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42). The [wired tensor seam](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) motivates pricing the join **in addition to** within-piece loss, and the [compact phase correction](https://github.com/eliottcassidy2000/math/commit/3c62c45262a76fa26679ff406aa759fbca47e408) distinguishes a sharp coefficient from an order bound. The result concerns the prescribed lobe fixtures in the limiting entropy model.
