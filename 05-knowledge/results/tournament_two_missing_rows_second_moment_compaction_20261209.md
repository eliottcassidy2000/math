# The two missing rows: +2, two doublings, and what a second moment retains

This extends the [two-face tiling pullback](../../01-canon/theorems/THM-796-three-sorted-recursive-tiling-line-node-incidence.md), [Session 222's typed recursions](session222_tiling_recursions_20261107/README.md), the [paired binary tilings](binary_clock_paley_mahler_20261207/README.md), and the [pointed probe null space](pointed_fate_tables_and_directional_tournament_probes_20261209.md). The distinction is between storing a new perspective and copying a statistic. The formulas below keep labels and, for a double, the pairing of the two sheets.

## 1. +2: two endpoint views and the apex bit

Let \(A\) be the skew adjacency matrix (\(A_{ij}=+1\) for \(i\to j\)) on an \(n\)-vertex tournament in its fixed-path chart. The free tiles are the nonconsecutive chords, \(\binom{n-1}{2}\) bits. Add a first and last vertex along the path. Each new endpoint supplies \(n-1\) free incident comparisons after its one path edge is fixed. **Neither missing row sees the edge between the two new endpoints.** Their common old chart plus these two rows plus that apex bit is precisely the \(\binom{n+1}{2}\)-bit enlarged chart, i.e. \(2n-1\) extra bits. This is the endpoint-face pullback, not the separate [Moore grid's missing matching rows](moore57_tournament_observers_20261124/moore_grid_pipeline.md).

Here is a coordinate-free version of the same dimension count. Put \(V=\mathbf1^\perp\) and \(P=I-J/n\). The centered skew operator \(C=PAP\), restricted to \(V\), is the cycle component; \(s=A\mathbf1\) supplies the removed gradient:
\[
 A=C+(s\mathbf1^\top-\mathbf1s^\top)/n.
\]
Differences of two real skew charts with the same \(C\) are gradients. If they also agree on the fixed Hamiltonian path, the gradient potential is equal along each edge of a connected spanning path, hence constant. Thus \(C\) is a **lossless real coordinate** in the framed chart, not a claim that a score vector determines a tournament. The independent dimensions for the off-path comparisons are exactly \(\dim\bigwedge^2 V\). In the enlarged centered space, \(V' = V\oplus U\) adds a two-dimensional endpoint space \(U\). Therefore
\[
 \bigwedge\nolimits^2 V'
   =\bigwedge\nolimits^2 V\ \oplus\ (V\otimes U)\ \oplus\ \bigwedge\nolimits^2 U .
\]
The latter two summands have dimensions \(2(n-1)\) and one. A vertex is a coordinate direction; a relational comparison lives on a **pair** of directions. Pairing the two new perspectives with each other gives the extra bit beyond the two rows.

A useful direct basis for \(U\) is the difference \(u=(e_{\rm src}-e_{\rm snk})/\sqrt2\) and the centered sum \(v=\sqrt{n/(2(n+2))}(e_{\rm src}+e_{\rm snk}-2\mathbf1/n)\), where \(\mathbf1\) is extended by zero at the endpoints. Write \(a_i=A'_{\rm src,i}\), \(b_i=A'_{i,\rm snk}\), and \(\gamma=A'_{\rm src,snk}\), and put \(\beta=\sqrt{n/(2(n+2))}\). The old-space projections of \(A'u,A'v\) and their mutual skew entry are
\[
 -P(a+b)/\sqrt2,\quad
 \beta P(b-a-2s/n),\quad
 u^\top A'v=\sqrt2\beta\big(\gamma-\operatorname{mean}(a+b)\big).
\]
So the two real rows distinguish sum and difference of the incoming views. When endpoints are a **true source and sink**, \(a=b=\mathbf1,\gamma=1\): the difference direction adds no old-centered signal, the other row contains only the old scores, and the last entry is a fixed \(-\sqrt{n/(n+2)}\). This is a section of the full \(2n-1\)-bit extension, not an arbitrary choice of those bits. It also preserves the Hamiltonian path count exactly, by prepending/appending the forced endpoints, and creates no new directed cycles.

## 2. Which ×2 actually restores the missing orientation?

Let \(G=AA^\top=-A^2\) be the full labelled row Gram. It records pairwise correlations of perspectives, not the directed signs \(A_{ij}\) separately.

| Operation | Output second-moment readout | What happens to the discarded arrows |
|---|---|---|
| True source/sink \(+2\) | Core block \(G+2J\); new columns \(s+\mathbf1,\,-s+\mathbf1\); endpoint block \(\begin{psmallmatrix}n+1&-n\\-n&n+1\end{psmallmatrix}\) | Only \((G,s)\) from the core |
| [Skew-Sylvester ×2](../../01-canon/theorems/THM-447-skew-sylvester-doubling.md), with rows \(A,A+I;\ A-I,-A\) | \(\operatorname{diag}(2G+I,2G+I)\) | Copies the Gram and rescales it, adding no core arrow information |
| Ordered-twin ×2, replace \(i\) by \(i^+\to i^-\); all cross-fiber comparisons echo \(A\) | In orthonormal symmetric/antisymmetric coordinates, \(\begin{psmallmatrix}4G+I&2A\\-2A&I\end{psmallmatrix}\) | The mixed correlation block recovers every original arrow |

For the first row, in order (old, source, sink) the new skew block has columns \([-\mathbf1,\mathbf1]\) with endpoint skew block \(\begin{psmallmatrix}0&1\\-1&0\end{psmallmatrix}\); multiply once. The new score vector is \((s,n+1,-n-1)\). The skew-Sylvester score vector is \((2s+\mathbf1,-\mathbf1)\), and its block square gives the indicated Gram. For the ordered twins, use \((i^++i^-)/\sqrt2\) and \((i^+-i^-)/\sqrt2\). The arrows between different pairs act only on the symmetric sheet (as \(2A\)), while the internal twin arrows give the cross identities, so the skew matrix in these coordinates is \(\begin{psmallmatrix}2A&-I\\I&0\end{psmallmatrix}\). Square and negate. The recovery uses the **relative phase of the two views**; retaining only the two diagonal blocks, or the spectrum without the pairing, loses this direct readout. This is not the ordered join of two whole boards, whose path count instead squares.

### A persistent loss certificate: same full Gram and scores, different path counts

Take the order-19 Paley tournament and the [archived non-Paley order-19 doubly regular control](../../04-computation/experiments/sierpinski_ocf_20261022/drt19_codes.txt). The Paley arrow is \(i\to j\) when \(j-i\) is a nonzero square mod 19. The second code is one bit per \(i<j\) in lexicographic order, with 1 for \(i\to j\). Both have outdegree 9 and exactly four common out-neighbors for each pair of vertices, directly checked from their arrows. This gives **the same labelled** \(G=19I-J\) and \(s=0\), but the exact path counts differ:

| board | Hamiltonian paths |
|---|---:|
| Paley 19 | 1,172,695,746,915 |
| archived non-Paley 19 | 1,172,732,961,771 |

For the replay start \(D[\{i\},i]=1\), add \(D[S,i]\) to \(D[S\cup\{j\},j]\) for each \(i\to j\notin S\), and sum the full-mask ending states. Positive states for a fixed mask count directed paths on that mask. The computed counts fit exact integer arithmetic (each induced-mask path can also be extended to a full path by successive standard tournament path insertions, with its original order preserved). These are not new enumerations of doubly regular isomorphism classes, but give an explicit collision for this summary. Every common word of source/sink padding and skew-Sylvester doubling produces identical \((G,s)\) between the resulting two boards, by the explicit update rules. After any number of paddings alone the distinct path counts also persist. Do not assume the same path-count gap after Sylvester steps without counting. One ordered-twin lift instead distinguishes the labelled boards immediately.

## 3. Select which perspectives to reveal, rather than copying them

Add one observer with incidence column \(w\in\{\pm1\}^n\) from old vertices to it. The full enlarged Gram is
\[
 \begin{pmatrix}G+ww^\top&-Aw\\w^\top A&n\end{pmatrix}.
\]
A true source or sink only probes \(w=\pm\mathbf1\), giving the score row. Allow a marked one-flip observer \(w_i=\mathbf1-2e_i\). Its new cross-correlations reveal \(Ae_i=(s-Aw_i)/2\), a complete directed column.

**Sharp number for coordinate probes:** for \(n\ge3\), \(n-2\) distinct single-flip probes in addition to the score direction always suffice and are sometimes necessary, **even given** \(G\). If \(n-2\) columns are known, the only unresolved comparison is between the last two vertices; its row sum determines it. If at least three columns are not probed, put a directed triangle on three of those vertices, give the triangle uniform cross-comparisons to each outside vertex (an ordered join suffices), and reverse just the triangle. Every observed column is unchanged. The triangle has zero scores and its skew matrix and negative have the same square; all cross Gram entries depend on the triangle only through its row sums. Hence the two completions have the same \(G,s\) and the same selected probe responses. For unrestricted real skew matrices, if the probe directions span \(W\), the unseen *linear* skew perturbations are precisely supported in \(\bigwedge^2W^\perp\). Thus rank \(n-1\) of the directional probes gives injectivity; fewer can hide a signed two-plane even if its Gram is also given. The coordinate witness proves the restricted tournament analogue without assuming an arbitrary real perturbation is an orientation.

## 4. The literal +2→×2 hiding in reflection-fixed tilings

Over \(\mathbb F_2\) reflect the fixed-path staircase in its converse diagonal, and let \(B\) be the subspace of reflection-fixed words. A two-cell orbit contributes a paired coordinate; its self-pairing and its pairing with any fixed word vanish in the binary dot product because the two entries are identical. Thus the radical \(B\cap B^\perp\) consists exactly of those paired coordinates. The quotient is freely indexed by the \(\lfloor(n-1)/2\rfloor\) individually fixed cells. On passing to \(n+2\), the outer row/column give \(2n-1\) tile bits in total, made up of \(n-1\) reflected pairs and one new fixed apex. Hence
\[
 \dim B \mapsto \dim B+n,\qquad
 \dim B/(B\cap B^\perp)\mapsto \dim B/(B\cap B^\perp)+1.
\]
The compact reflection report therefore really **doubles in size** under \(+2\), while the full reflected board space grows by \(2^n\). The trivially padded board picks the fixed apex orientation rather than varying it. The binary radical and the real skew decomposition answer different questions, but agree that the endpoint interface has one special cross-comparison.

**Research payoff:** copying a compressed report, or making its dimensions bigger, doesn't force recovery. A new perspective helps only if the mixed readout reaches the missing directions. This identifies exactly which endpoint or twin experiments expose the arrow information before trying to infer a global path or packing statistic.
