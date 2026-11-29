# Choosing the flank word around any marked tournament

**PROVED.** Fix any finite tournament exterior \(W\), two ports \(a,b\), and the arc \(a\to b\). Four endpoint statistics (one pair per side) suffice to compute the exact *change in the flip gain* under all transitive flank extensions below. For a reflected word, prescribing the new signed gain reduces to integer division, with at most two effective candidates unless a coefficient vanishes. The method allows directed cycles in \(W\).

Place \(W\) between a left and right transitive chain in an ordinal sum. On either chain let both ports have the same outgoing bit at each site. Read the left bits in path order as a binary integer \(X\), most significant bit first. Read the **reversed complement** of the right bits as \(Y\). Leading zeroes in either address give only an initial source or final sink. For a reflected word \(Y=X\).

Write \(c_v=[a\to v]-[b\to v]\). For every nonempty directed simple path \(P\) in \(W\) let \(h_P=H(W-V(P))\), with \(H(\varnothing)=1\). Form the four integers
\[
\begin{array}{ll}
 L=\displaystyle\sum_P c_{\rm last(P)}h_P,&
 L_e=\displaystyle\sum_{|P|\ {\rm even}}c_{\rm last(P)}h_P,\\
 R=\displaystyle\sum_P c_{\rm first(P)}h_P,&
 R_e=\displaystyle\sum_{|P|\ {\rm even}}c_{\rm first(P)}h_P .
\end{array}
\]
Here \(|P|\) counts sites. If \(g_0\) is the original signed gain divided by two, the extended half-gain is exactly
\[
       g=g_0+\lfloor X/2\rfloor L+(X\bmod2)L_e+
                      \lfloor Y/2\rfloor R+(Y\bmod2)R_e .
\]
In particular, for a reflected input of parity \(r\), solve
\[
                (L+R)q=g-g_0-r(L_e+R_e),\qquad X=2q+r.
\]
Retain each nonnegative integral solution. When \(L+R=0\) either the entire parity class works or none does. For two independent addresses the same equation has separate unknowns multiplying \(L,R\).

**Proof.** In the odd-cycle expansion every altered packing has a unique cycle through the marked arc. After deleting the arc from this cycle we read a nonempty exterior path; the rest of the packing avoids this path and the two ports. If its endpoints both lie in the old exterior, ordinal order prevents it from leaving that exterior. All additional packing cycles then lie in the old exterior as well. These contributions are exactly \(g_0\). If both endpoints are on flanks their common port bits make the signed difference zero for that path. A remaining path goes from the left into \(W\), or from \(W\) to the right. In the first case fix its old terminal segment \(P\). The signed multiplicity from its endpoints is the outgoing bit at the first left site times \(c_{\rm last(P)}\); the remaining packing has weight \(h_P\). At a left starting site with \(j>0\) later left sites available, exactly \(2^{j-1}\) subsets have the parity needed to make the cycle odd. At the last left site the cycle is odd exactly when \(|P|\) is even. Summing these geometric counts gives the two left terms. The right terms follow by starting in \(W\), with a zero bit at the final right site. The marked cycle itself contributes the canceled factor of two. This proves the formula. An integer subset-endpoint recurrence gives all four sums directly. [Code](shell_selector.py) · [Odd-cycle expansion](https://arxiv.org/abs/2307.05569)

## Three perfect-number seeds

For the exact directed flips on 6, 8 and 10 vertices in the [minimum-order perfect-center certificates](../chanpak_support_birth_grammar_20261122/PERFECT-BIRTH-SEAMS.md), the four numbers are as follows. In each row \(g_0=1\).

| Midpoint | \(L\) | \(R\) | \(L_e\) | \(R_e\) | Independent even addresses preserving \(+2\) |
|---:|---:|---:|---:|---:|---|
| 28 | 9 | \(-3\) | 5 | \(-2\) | \(X=2t,\ Y=6t\) |
| 496 | \(-3\) | \(-3\) | \(-2\) | \(-1\) | only \(X=Y=0\) |
| 8,128 | \(-164\) | 50 | \(-83\) | 30 | \(X=50t,\ Y=164t\) |

Here \(t\) is any nonnegative integer. An even address encodes a word, not a block length. For example the 8,128 seed accepts \(X=50\) (binary \(110010\)) and \(Y=164\) (binary \(10100100\)); the chronological right word is \(11011010\). These new tournaments retain the exact gain, while their midpoint changes. For each of the three listed seeds the only reflected address preserving the signed gain \(+2\) is zero. The [triangle rotation construction](PENTAGON.md) supplies contrasting seeds for which every independent choice works.

## The minimum exterior feedback size at 8,128

**PROVED with finite-exact inputs.** Among *all* one-arc crossings of 8,128, the minimum number of additional sites one must delete after removing the two endpoints to leave a transitive tournament is **one**. The all-order lower bound is the [transitive-exterior inverse](CENTRAL.md). The following twelve-site witness gives the upper bound.

Take a transitive order on \(0,\ldots,8\), smaller beating larger. Add vertex 9 with outgoing mask 232 on those nine sites. Add \(a=10,b=11\) with outgoing masks 545 and 984 on \(0,\ldots,9\), and with \(a\to b\). The Hamiltonian counts before and after reversing just \(10\to11\) are **8,127 and 8,129**. The two exclusive outgoing sets are \(\{0,5\}\) and \(\{3,4,6,7,8\}\), giving ten shared directed squares. The only exterior directed triangles are
\[
 (3,4,9),\ (3,8,9),\ (5,8,9),\ (6,8,9),\ (7,8,9)
\]
as unoriented supports. Deleting 9 destroys them all. The [bounded strong-component search](CENTRAL.md) excludes every exterior with zero to four directed triangles, so this witness simultaneously minimizes the number of exterior triangles and the exterior feedback size. The ten-site witness in the preceding table minimizes total order and has sixteen exterior triangles, a different extremal question.

Both endpoints of this twelve-site witness have trivial automorphism group and degree multisets asymmetric under \(d\mapsto11-d\). Thus they lie in two different merged converse-pair nodes, with tiling masses **16,254 and 16,258**. Exactly **7,738** Hamiltonian paths survive the flip; the other paths number 389 before and 391 after. Each surviving path gives a different common framed presentation by rigidity, with a black complement line on each side of the physical reversal. The five-triangle minimum and the two resulting even tiling masses refer to the same concrete tournaments.

The four integer coefficients of this new witness are \(L=-2901,R=1920,L_e=-1464,R_e=970\). The [independent direct check](shell_selector.py) lists its exterior triangles, counts physical Hamiltonian paths by their last vertex, and tests the extension formula on the smaller seeds.
