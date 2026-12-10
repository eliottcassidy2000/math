# Sharp bipartization of mixed path subdivisions

December 10, 2026. **Proved special case of [Erdős #23](https://conjectures.io/problems/erdos23-erdos-23); the unrestricted problem remains open.** This is a cut certificate, not a pentagon coloring or a Lean submission. For context on general graphs, see [Balogh–Clemen–Lidický](https://arxiv.org/abs/2103.14179).

## Statement

Let \(G\) be built from a loopless multigraph on a set of hubs by replacing **each** edge by a path of length at least two; distinct paths have disjoint interiors. Lengths, parities, endpoint pairs, and parallel multiplicities are unrestricted. Give the vertices nonnegative masses \(w_v\) of total \(W\), and each edge \(uv\) cost \(w_uw_v\). Then a cut leaves monochromatic edge cost at most \(W^2/25\). The result therefore holds for every ordinary graph homomorphic to such a template: use fiber sizes as masses, lift a template cut, and note that each charged fiber pair contains at most its product of sizes in edges.

For \(W>0\), equality for a complete weighted template occurs only when the support is a balanced pentagon after merging false twins. The bound is sharp, including for integer blow-ups.

## Exact reduction and two cuts

Normalize \(W=1\). For a replacement path \(P\) with endpoints \(u,v\), put \(b_P=\min_{xy\in E(P)}w_x w_y\). For fixed hub signs, extend them over \(P\) at cost zero if their difference agrees with the length parity and otherwise at cost exactly \(b_P\). Indeed an alternating extension works in the first case, and in the second case at least one failure is unavoidable and one failure at a cheapest edge suffices. Interior disjointness makes these extensions independent. Thus the cut problem is exactly a signed weighted optimization on the hubs, not a count of all edges on the paths.

Write \(h,e,o\) for the total masses on the hubs, on the even-path interiors, and on the odd-path interiors. Put \(B_e=\sum_{P\text{ even}} b_P\) and \(B_o=\sum_{P\text{ odd}}b_P\). All hub signs equal gives cost \(B_o\); independent fair hub signs give expected cost \((B_e+B_o)/2\), since the endpoints of every path are distinct. Consequently there exists a cut with cost
\[
D\le \min\{B_o,(B_e+B_o)/2\}.
\]

For an even path with interior mass \(m\), the two endpoint edges imply \(b_P\le \min(w_u,w_v)m\le hm/2\), even when their interior endpoint is the same vertex. For an odd path \(P\), the two endpoint edges have **different** interior endpoints of masses \(a,b\). With \(s=w_u,t=w_v\), we have
\[
b_P\le \min(sa,tb)\le \frac{st}{s+t}(a+b)\le \frac{h m}{4}
\]
(the zero denominator gives zero cost). The odd path also has an internal edge, whose cost is at most \(m^2/4\). Summing gives \(B_e\le he/2\) and \(B_o\le \min(ho,o^2)/4\). The two regimes are now exact:
\[
\begin{array}{ll}
 o\le2/5:&D\le o^2/4\le1/25,\\
 o\ge2/5:&D\le h(2-2h-o)/8
             \le 1/25-(h-2/5)^2/4.
\end{array}
\]
One can derandomize the second cut by fixing hub signs in order, always choosing a sign with no larger conditional expected failure cost.

## Equality and a non-pentagon control

Equality implies \(o=h=2/5\), \(e=1/5\), and \(B_o=B_e=1/25\). Equality in \(\sum_{P\text{ odd}}m_P^2\le o^2\) places all odd interior mass on one path. Equality in that path's endpoint bound places all hub mass on its two endpoints, \(1/5\) each, and forces its first and last interior masses to be positive and equal. Its internal edge bound forces the odd interior mass onto two adjacent vertices. Therefore the path has length three and both interior masses are \(1/5\). Any even path of positive mass must have these same hubs as endpoints and reach \(hm_P/2\); both first and last interior vertices must carry all its interior mass, so the path has length two. Their internal vertices are twins of combined mass \(1/5\). Merging them gives the balanced \(C_5\); splitting them does not improve the minimum, as also follows from the exact signed reduction. Conversely this support attains \(1/25\).

The scope really goes beyond graphs homomorphic to \(C_5\). Take three hubs and for each hub pair put one length-two and one length-three path. A map to \(C_5\) would force the endpoints of each pair to differ by \(\pm2\) modulo five: the length-two walk differences are \(0,\pm2\) and the length-three ones are \(\pm1,\pm2\). Three such pairs are impossible because the distance-two graph on \(C_5\) is again triangle-free. On this 12-vertex example the signed reduction gives exactly three deletions at unit masses, independently of the hub signs.

An exact integer sanity check compared exhaustive signings on all vertices against the reduced hub optimization on 240 seeded templates (2–4 hubs, up to three paths, lengths 2–4, masses 0–7), and also checked the balanced pentagon and the 12-vertex obstruction. All comparisons agreed.

## Archive bridges and next test

- [Session 265's folded path cuts](https://github.com/eliottcassidy2000/math/commit/17a27f63bbcaba9525e8ab7147ecc8267114662a) separates what a path reduction loses from the rooted parity it retains. Here retaining precisely the endpoint parity and the cheapest edge gives exact composition.
- [The tournament extension cut law](https://github.com/eliottcassidy2000/math/commit/f5076a605f36777c190499e26c00f9271795acc3) moves a combinatorial count to a hub cut with nonnegative weights. Here the weights instead support both equality and inequality demands, and comparing the two hub sign laws is stronger than treating every path alike.
- [Induced square-sum subdivisions](https://github.com/eliottcassidy2000/math/commit/ad88fbf125ad89613c6b19196929c26c0925d26c) give arithmetic hosts for disjoint detours. Specifically, their one-subdivision hosts are all-even and hence have zero cost in this reduction; the mixed-parity statement needs genuine odd detours and is not a consequence of that embedding.

A next case is to allow a matching of unsubdivided hub edges. Set each matching pair to opposite signs and choose independent pair flips: this keeps the two-cut argument for paths between different pairs but changes the parity loss inside pairs. A length-two path on a matched pair is excluded by triangle-freeness, while longer even paths can occur. The remaining question is whether their stronger bottleneck estimate funds the forced inside-pair losses without worsening \(1/25\). No unrestricted or matching-case claim is made here.
