# Odd self-converse tournaments: the middle vertex gives an exact residue switch

The [even mirror obstruction](https://github.com/eliottcassidy2000/math/blob/1b41287a469c12c0c6d7a758ea6ec89ca09f7252/research/hardy-chan-pak-even-self-converse-mod-eight-cycle-intersection.md) disappears at odd order. Here is an exact criterion using the smaller [owner tournament](https://github.com/eliottcassidy2000/math/blob/b3553b41fb00dcace92ba21724d90401c83b17cf/research/riemann-chan-pak-mirror-path-owner-tournament.md), with no cross-block sign marks.

Let f be the fixed vertex of the involutive anti-automorphism and let U be the tournament on the mirror pairs. Define two preferred signs on each pair i: b_i for an arc f→i_(b_i), and c_i for an arc i_(c_i)→i_(1−c_i) across its internal seam. Let P_i be the number of all directed simple paths in U starting at i, including the one-vertex path. Then
```
h(T) ≡ 1+2 Σ_i [b_i=c_i] P_i (mod 4).
```
In particular, for every nonempty owner tournament there is a pair at which flipping the two mirror-related arcs incident to f switches the full count between 1 and 3 modulo four, regardless of all edge signs. Indeed Σ_i P_i is odd: partition all nonempty directed simple paths by vertex set, and each nonempty induced tournament contributes an odd number by Rédei.

## Proof

The [Grinberg–Stanley expansion](https://arxiv.org/abs/2307.05569) says that the bit (h(T)−1)/2 mod 2 is the parity of nontrivial odd directed cycles. Group cycles with their reversed mirrors. Fixed cycles are exactly
```
f → v_1 → ... → v_k → α(v_k) → ... → α(v_1) → f
```
for one representative from each of k≥1 distinct pairs. This representation is unique because the directed cycle is anchored at f and its orientation is already specified.

Fix the order of the chosen pairs, and denote an adjacency by F if its earlier pair owns its sign constraint, B otherwise. Include b at the first pair and c at the last. An order contributes oddly only when all pair bits are tested and compatible. Since an interior pair is untested exactly at an F→B transition, only orders of type B^r F^(k−1−r) can contribute. There is exactly one doubly tested pair, the pivot. For k>1 reverse the order, which preserves the no-missing condition and the pivot. With an interior pivot, both required signs complement under reversal, so consistency is unchanged and the two orders cancel mod 2. For an endpoint pivot, precisely one order is a directed simple path in U starting at the pivot. If that first edge requires sign s, the two consistency indicators are [s=b_i] and [1−s=c_i]; their sum mod 2 is [b_i=c_i]. For k=1 there is just the single cycle test [b_i=c_i], exactly the contribution from the trivial rooted path. Sum over all nonempty subsets and rooted directed orders. This proves the criterion.

Independent replay over 180 odd-order self-converse tournaments with one through six mirror pairs used full Hamilton-path subset DP mod 4, compared against direct enumeration of the rooted simple paths in U. This determines a residue switch for the full count, not exact coverage of the odd integers.
