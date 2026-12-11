# A bridged Walsh motif transports the entire marked quotient tree

This extends the [degree-14 converse-even seam detector](https://github.com/eliottcassidy2000/math/commit/8ee3657336ccf8f6cd659d549fd8c247c0d5b223) of Euler and Hadamard. One unmarked scalar can miss a whole seam. An exact coefficient, taken in a family of per-block perturbations, recovers the signed product on **any marked quotient tree**. In particular this gives a readout of every individual seam sign using the same degree-14 statistic, with no distinct-child hypothesis.

## The extraction rule

Take connected bridgeless nonempty simple oriented graphs \(H_v\), one per vertex of an oriented tree \(T\). Join them by one physical edge per oriented edge \(v\to w\) of \(T\), choosing any attachment points. Write \(d_v=|E(H_v)|\), assumed positive and pairwise distinct, and let \(F\) be the resulting graph. Let a host be a substitution with child skew matrices \(D_i\) and constant cross sign \(s_{ij}=-s_{ji}\). More generally the quotient weights can be arbitrary real skew entries. Use the weighted skew kernel
\[
W_{ab}=\begin{cases}x_i(D_i)_{ab}&a,b\text{ in child }i,\\z s_{ij}&a\text{ in }i,\ b\text{ in }j.\end{cases}
\]
The signed hom sum \(P_F=\sum_f\prod_{a\to b\in F}W_{f(a),f(b)}\) is a homogeneous polynomial. For any injection \(\iota:V(T)\to \{\text{children}\}\),
\[
 [z^{|T|-1}\prod_{v}x_{\iota(v)}^{d_v}]P_F
 =\prod_{v\to w\in T}s_{\iota(v),\iota(w)}
  \prod_v\operatorname{hom}_{\pm}(H_v,D_{\iota(v)}).
\]

Indeed a contributing assignment visits at least \(|T|\) colors, since all selected internal variables have positive exponents. Its multigraph of cross edges on the visited colors is connected. It has \(|T|-1\) edges, so it visits exactly the selected colors, and the multigraph is a tree. Deleting any one cross edge disconnects the original motif, since the cut of the color tree has no other cross edge. Thus the cross edges are precisely the gluing bridges, and every \(H_v\) is monochromatic. Every selected color occurs on one module. The distinct internal degrees identify which module. The cross factors are now independent of the chosen vertices within each child, which proves the product law even if the attachments share vertices within a module. Without distinct degrees, the coefficient is the sum over the degree-preserving bijections instead. The same statement works with signed injective counts in place of hom sums: the chosen children are distinct.

The polynomial can be read from independent physical reversals with biases \(x_i,z\). For injective counts it is the whole noisy expectation. For hom counts the degree-\(|E(F)|\) component keeps only maps using each unordered host edge at most once: reuse contributes at lower degree. To recover the full weighted hom polynomial from physical noise, use independent copies for source edges, or implement \(P_F\) directly on the mean matrix. Thus in the actual one-copy physical expectation the exact same coefficient rule holds with each local hom restricted to **edge-injective** maps. A term at top degree never uses coincident unordered host edges; in the surviving monochromatic modules this is precisely a local restriction, since the bridges use distinct pairs of child colors. This distinction matters for closed walks such as even cycles.

## Concrete degree-14 read in one fixed child geometry

Use Euler's nine-edge motif with forward edges 01,02,03,04,05,12,14,15,23. The only degree-one-free connectivity requirement here is bridgelessness, which this support satisfies: the cycles through 012, 023, 014, 015 cover every edge. Pair it with a directed square. In the weighted hom model put Euler's same regular 11-vertex board in **every** child. Its readings are \(-512\) and \(2554\), respectively, so the coefficient of \(zx_i^9x_j^4\) is \(-1307648\,s_{ij}\). For a single noisy physical copy the edge-injective square reading is 464 (noninjective closed walks dropped), and the nine-edge reading stays −512, so the analogous top-degree coefficient is −237568 times the seam sign. The fully injective statistic gives these same local values. No block is geometrically privileged; the selection is made by the perturbation grades. The statistic is converse-even since it has 14 edges, yet it recovers the sign relative to the marked internal reference orientations. Simultaneously reversing every internal reference and every cross sign preserves the statistic.

For any tree on \(m\ge2\) vertices, take distinct directed even cycles of lengths \(4,6,\ldots\) as modules, except use one Euler motif when \(m\) is even. The total edge number is even, so the readout remains converse-even. Every even-cycle hom sum is nonzero on the same board: it is \(\operatorname{tr}D^{2r}=(-1)^r\sum_a\lambda_a^{2r}\), with some \(\lambda_a\ne0\) for the skew spectrum \(i\lambda_a\). Thus there is no bound on the size of the *marked quotient tree* in the weighted model, with 11-vertex children throughout. This is coefficient extraction, not an assertion of a uniform stability margin for estimation from finite noisy samples.

For balanced quotient currents, mark a reference vertex \(o\). One scalar coefficient per pair disjoint from \(o\) determines the remaining edges by the row-sum equations. The number \(\binom{k-1}{2}\) is optimal among linear real measurements for arbitrary skew zero-divergence weights on \(k\) vertices, since that is the dimension. No such real-linear lower bound is claimed for the finite class of \(\pm1\) tournaments.
