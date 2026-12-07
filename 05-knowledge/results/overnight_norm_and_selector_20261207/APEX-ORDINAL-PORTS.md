# Four exact ports for a shared apex and an adaptive-bank test

December 7, 2026, overnight tournament wave. Builds on the [one-apex odd-cycle cut](../dehn_marked_seams_and_angular_budget_20261207/README.md) and contrasts the [interleaved transitive-spine switches](../chanpak_mixed_defects_20261115/INTERLEAVED.md). This is an architecture theorem, not a claim about all tournament source changes.

## 1. A local move has a four-number interface, exactly

Take an ordinal join of nonempty tournament blocks \(B_1\to\cdots\to B_k\), with one shared apex \(a\). Fix a block \(B\). Its mask \(C\subseteq B\) is the set of vertices beaten by the apex. Put \(H(\varnothing)=1\); write \(H_{\to C}(S)\) for the number of Hamiltonian paths in \(B[S]\) ending in \(C\), and \(H_{C\to}(S)\) for those starting in \(C\). For parity \(\epsilon\) define
\[
 L_\epsilon(C)=\sum_{\substack{\varnothing\ne S\subseteq B\\ |S|\equiv\epsilon(2)}}H_{C\to}(S)H(B\setminus S),\qquad
 R_\epsilon(C)=\sum_{\substack{\varnothing\ne S\subseteq B\\ |S|\equiv\epsilon(2)}}H_{\to B\setminus C}(S)H(B\setminus S).
\]
These are four path-cover readings, not the four rooted path totals of the whole tournament. Write \(b=H(B)\) and let \(D\) be the count change from \(C\) to \(C'\) on \(B+a\) alone. Then the following are equivalent:

1. All four readings are preserved.
2. In *every* ordinal exterior of \(B\) under the same shared apex, the count changes by \(D\) times the product of the other blocks' ordinary path counts.

For sufficiency use the [Grinberg–Stanley identity](https://arxiv.org/abs/2307.05569): a set of disjoint directed odd cycles carries weight two per cycle and the empty packing has weight one. All cycles avoiding \(a\) lie inside blocks. A cycle through \(a\) reads a directed path of even vertex count in the remainder. For the first and last visited blocks, split the path's vertex set off and count all odd-cycle packings on the complement via \(H(B_i\setminus S)\). The resulting first/last factors are precisely \(L_\epsilon\) and \(R_\epsilon\). In each strict intermediate block the left and right contacts impose no endpoint condition; sum \(H(S)H(B_i\setminus S)\) by the same parity, permitting \(S=\varnothing\). Sum over even total parity. Thus a spanning-across-blocks contribution does not change when the four numbers are equal. A cycle through \(a\) confined to \(B\) gives the local change \(D\) times the other blocks' path counts.

For necessity, take a preceding singleton beaten by \(a\). The crossing correction to \(D\) is \(2\Delta R_{\mathrm{odd}}\). With two preceding singletons both beaten by \(a\), the crossing correction is \(2(2\Delta R_{\mathrm{odd}}+\Delta R_{\mathrm{even}})\), since either singleton or both can be used. These two tests recover both right ports. The two reversed tests following \(B\), with the apex losing to each singleton, recover both left ports. This recovers the universal interface from four literal probes. It does not prove neutrality to exteriors with nonordinal cross-arcs.

## 2. A wall in a fixed bank, plus a decoder for changing factors

Use \(k\) independent masks of the above kind, one in each disjoint block; each has a local +2 switch. Put \(P=\prod b_i\), and \(H_0\) for the baseline of the layout. The simultaneous count is exactly
\[
 H_0+2\sum_{i=1}^k (P/b_i)e_i,\qquad e_i\in\{0,1\}.
\]
Adding unchanged exterior blocks multiplies each step by their path count product, but also changes the baseline. To physically preserve positive apex starts and ends, start the remainder with a singleton that the apex beats and finish it with a singleton that beats the apex. There is a spanning directed cycle obtained by following a Hamiltonian path in each block. The two apex endpoint counts are both exactly \(P\) in every setting, because in an apex-start or apex-end path the rest has to follow the ordinal block order.

A block with \(b_i=1\) is transitive: any directed triangle would contribute 2 to the odd-cycle expansion. For a transitive block the total \(L_{\rm even}+L_{\rm odd}\) is an injective binary address, with weight \(2^{b_{\rm size}-i}\) at site \(i\) in 1-based spine order. Thus a nontrivial universally neutral switch cannot use a factor-one block. For a fixed finite bank, therefore, all active \(b_i\) are at least 3 and the one-layout integer stride of the half-count changes is a multiple of
\[
 G=\gcd_i(P/b_i)=P/\operatorname{lcm}_i b_i.
\]
This grows at least as \(3^k\) divided by the fixed bank lcm; enlarging that same repair stack freezes rather than frees residues. This is a one-layout statement, not a uniform restriction on its absolute baselines as other layouts are varied.

If, instead, one finds pairwise coprime active factors, \(G=1\). There is then an **exact inverse** inside the layout: set \(r=(N-H_0)/2\); modulo \(b_i\) the bit must be \(r(P/b_i)^{-1}\bmod b_i\), necessarily 0 or 1. Recombine and compare with the absolute \(r\); even a passed residue test could be displaced by \(P\). Pairwise coprime factors give exactly \(2^k\) distinct residues modulo \(P\), not coverage of all residues. One must still choose the factors and baseline from the target or give the controls more states.

## 3. A physical coprime pair with preserved continuation

In outgoing-bit-mask notation (low bit for vertex zero), direct subset recurrences give these blocks:

| \(b=H(B)\) | Block outgoing masks | Local apex masks | \((L_0,L_1,R_0,R_1)\) for both | \(H(B+a)\) |
|---:|---|---|---|---|
| 175 | 112,97,67,7,14,28,56 | 80 → 96 | 234,284,585,710 | 559 → 561 |
| 3357 | 226,452,393,275,39,78,156,312,113 | 336 → 416 | 7215,8334,14430,16668 | 14207 → 14209 |

Join the two blocks with the two endpoint guards just described, under the same apex. The four exact counts, in setting order \(\varnothing,\{2\},\{1\},\{1,2\}\), are
\[
214812665,\quad214813015,\quad214819379,\quad214819729 .
\]
The steps are \(2\cdot175=350\) and \(2\cdot3357=6714\). The half-steps are coprime and both apex endpoint counts stay \(587475=175\cdot3357\). This is an actual independent physical pair, not two abstract directions obtained from a gcd. It gives four exact keyed residues, not a +2 step. For reproduction, calculate subset endpoints by \(E(S,v)=\sum_{w\to v} E(S-v,w)\), initialized at \(E(\{v\},v)=1\), and similarly for starts; sum over subsets for the port columns. The four 19-vertex outputs were separately checked using only this endpoint recurrence on the assembled tournaments, not the port law. Both blocks are cyclic circulants, so rotations alone guarantee that equal-cardinality apex masks have equal ports; the changes in the unrooted Hamilton counts are the nontrivial readings.

The remaining issue is sharp. Pairwise coprimality defeats the fixed-bank stride; it does not supply the required finite carries or the prescribed baseline. An expanding reservoir with adaptable factors or thicker per-coordinate port fibres would be needed to turn this into a Chan–Pak selector. The analogy with the [moving Pell rank sieve](NORM-ADDRESS-SIEVE.md) is specifically that retaining which local factor owns which condition gives an exact decoder which is invisible to the scalar gcd.
