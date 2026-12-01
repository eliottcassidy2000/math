# One board for both ternary digits, and both neighbors of the Recamán hole

**Status (2026-12-01).** Exact constructions and replay, following [the landing gate](../recaman_852655_landing_gates_20261201/README.md) and the [shared-pivot theorem](../chanpak_anchored_ternary_bypass_20261201/README.md). Neither coverage conjecture is claimed.

## A sink with many switches has an exact quadratic response

Fix a core \(B\), \(h=H(B)\). Append two sinks \(a\to b\), with every vertex of \(B\) beating both. For a set \(S\subseteq B\), reverse exactly \(u\to b\) with \(u\in S\). Let \(R_u=\sum_P H(B-P)\), summed over nonempty directed paths \(P\) starting at \(u\). Let \(E_{uv}\) be the same weighted sum restricted to even-vertex paths from \(u\) to \(v\). Then
\[
 H(S)=h+2\sum_{u\in S}R_u-2\sum_{u\ne v\in S}E_{uv}.
\]
In the odd-cycle collection formula, every new cycle contains \(b\), so only one can be packed. A path starting at a flipped contact closes through \(a,b\) when it has odd vertex count, and through \(b\) alone when it has even vertex count. In the latter case its closing arc is missing exactly when its other endpoint is also flipped. The remaining sink, if present, does not change the complementary count. This accounts for every term.

The response is quadratic in the switch bits, with strictly negative pair interactions: the direct arc on any pair \(u,v\) gives \(E_{uv}+E_{vu}\ge H(B-\{u,v\})\ge1\). Thus **no two contacts on this common sink are additive**; every third or higher mixed difference vanishes. The single-contact readings can still coexist on one board and be selected one at a time.

## An infinite shared board with both \(3h+2\) and \(3h+4\)

Let \(C\) be a forward chain of \(k\ge2\) vertices ending at \(r\). Together with \(x,y,z\), orient
\[
 z\to x,\qquad y\to z,x,\qquad z,x\to C,\qquad C\to y.
\]
Every odd cycle uses \(y\). The routes from \(y\) into a nonempty chain subset are via \(x\), via \(z\), or via \(z,x\); odd length requires an odd subset size in the first two cases or positive even size in the third. Thus \(h=1+2(3\cdot 2^{k-1}-1)=3\cdot2^k-1\).

The pivot defect \(R_u-h\) counts two-path covers whose second path starts at \(u\) and whose first path ends at an out-neighbor of \(u\). At \(r\) the only exit is \(y\); after deleting \(r\) there is just one Hamiltonian path ending at \(y\), going \(z,x,C-r,y\). At \(y\), the first path must be just \(x\) or just \(z\): no chain vertex can reach either without \(y\), and putting both \(x,z\) into the first path leaves \(y\) unable to reach the chain. Either singleton allows one second path. The defects are therefore 1 and 2.

For \(E_{ry}\), only the direct path contributes; its complement is transitive. For \(E_{yr}\), all complements are transitive. A path via \(z\) can use or omit \(x\) and choose a subset of the first \(k-1\) chain vertices; even length allows \(2^{k-1}\) selections. Via \(x\) alone it allows \(2^{k-2}\). Consequently
\[
 (H(\emptyset),H(\{r\}),H(\{y\}),H(\{r,y\}))
   =\bigl(h,3h+2,3h+4,(9h+7)/2\bigr).
\]
For instance the same two-sink board over the six-vertex \(23\)-core gives \(23,71,73,107\). The unshifted \(3h\) is available by a separate ordered triangle join; it is not the no-flip state of this board. These bases are sparse; a prescribed-\(h\) inverse remains open.

## The Recamán ladder and the three exact tournament targets

From \((n,a(n))=(246755,852656)\), the alternating subtraction/addition pattern tests fresh low values \(605900-j\) and blocked alternatives \(359143-3j\). This gives the 17 new upper values \(852656,\ldots,852672\) at indices \(246755+2j\), \(0\le j\le16\). At \(j=16\) the second subtraction candidate \(359095\) is new, so the walk takes it at index 246789 instead of extending the upper lane. The script checks both sets against the same initial history. The successor 852656 occurs only at 246755 through step 852656, and cannot recur later by the replacement rule. Therefore the one-subtraction launch via this successor cannot produce a late first hit of 852655; longer routes remain open.

All three odd tournament targets have explicit ordered joins:

| Count | Factor counts | Total vertices |
| ---: | --- | ---: |
| 852653 | \(163\cdot5231\) | 18 |
| 852655 | \(5\cdot31\cdot5501\) | 20 |
| 852657 | \(3\cdot13\cdot21863\) | 19 |

These are separate hosts, not an arc-reversal claim. The 163 factor is from the [isogeny-level chart](../ten_odd_isogeny_levels_20261201/README.md). The replay independently checks all masks, seven shared-board switch tuples, and the Recamán lane and launch claims.
