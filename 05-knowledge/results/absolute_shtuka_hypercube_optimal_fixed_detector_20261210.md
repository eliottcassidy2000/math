# Half the hypercube: the sharp fixed-residue rank of the plus detector

December 10, 2026. The [middle-layer construction](absolute_shtuka_middle_layer_central_displacement_20261210.md) and the seminar's [Sperner bound for binary code lifts](https://app.slack.com/archives/C0CR5PHT4LR/p1796899588823709) motivate allowing different powers of two along the cube at once. The answer is parity, rather than one Hamming layer.

Let \(G\) be plus-type extraspecial of order \(2^{1+2n}\), and \(V\) its \(2^n\)-dimensional rational central-minus signed permutation representation. Among **all** \(G\)-stable full lattices \(W\subset V\),
\[
 \max_W\dim_{\mathbf F_2}(W/2W)^G=2^{n-1}.
\]
For \(n\ge2\) this gives an essential first-dyadic augmentation at sharp total rank \(2^{2n}+2n-1+2^n\) with central displacement exactly \(2^{n-1}\). This is optimal among gluing constructions that use pointwise invariant detector residues; it is not an upper bound on arbitrary module gluings.

## The bound from one pair of involutions

More generally suppose two integral involutions \(A,B\) on \(W\) satisfy \(AB=-BA\), with \(W\) of rank \(2m\). Split rationally into the eigenspaces \(V_+,V_-\) for \(A\). Both have dimension \(m\) since \(B\) exchanges them. Write \(L_\pm=W\cap V_\pm\), \(L=L_+\oplus L_-\). Then \(2W\subset L\subset W\), because the two doubled projections are \(1+A\) and \(1-A\).

A residue fixed by \(A\) must come from \(L\): if \((A-1)w\in 2W\), it lies in \(2W\cap V_-=2L_-\), hence the negative component of \(w\) is in \(L_-\), and the positive one is in \(L_+\). Conversely the image \(L/2W\) is \(A\)-fixed. Identify \(L/2L\) with \(U\oplus U\) using \(B\) to identify the two factors. The subspace \(K=2W/2L\) has zero intersection with either axis, again by \(2W\cap V_\pm=2L_\pm\). Thus on \(L/2W\), \(B-1\) has rank \(m-\dim(K\cap\Delta)\), where \(\Delta\) is the diagonal (its image before quotienting). The common fixed space is of dimension
\[
 (2m-\dim K)-(m-\dim(K\cap\Delta))\le m.
\]
Apply this to any matching translation and sign generator in the plus representation.

## The cube attains it

Let \(g_i\) denote the basis translations in the integral group-ring model, and \(s_i\) the corresponding coordinate signs; \(s_i\) sends \(g_i\) to \(-g_i\) on group-ring coordinates and fixes the other \(g_j\). Write \(x_S=\prod_{i\in S}(g_i-1)\); these form an integral basis. For any integer weights \(a_S\) put \(e_S=2^{a_S}x_S\). The span is stable exactly when, on each edge \(S\subset S+i\),
\[
 a_S-a_{S+i}\in\{0,1\}.
\]
In fact \(g_i-1\) moves \(x_S\) to \(x_{S+i}\) when \(i\notin S\), and to \(-2x_S\) when \(i\in S\). The operator \(s_i-1\) kills \(x_S\) for \(i\notin S\), and otherwise gives \(-2x_S-2x_{S-i}\).

Modulo two each edge now has exactly one active direction: up under \(g_i-1\) for equal weights, down under \(s_i-1\) for a unit drop. For each operator the nonzero images of its source vertices are pairwise distinct basis vectors, so common invariants are precisely the span of sinks. Take
\[
 a_S=-\lceil |S|/2\rceil .
\]
All edges point from odd to even cardinality, giving exactly \(2^{n-1}\) sinks. Moreover these or the reverse parity class are the only maximal sink sets in the weighted cube: sinks are independent, and in a connected regular bipartite graph an independent set of half the vertices forces its complement to be independent by counting edges. Thus the two maximizing weight systems in this family, up to common shift, are the two parity orientations.

For the essential augmentation, glue the \(2^{n-1}\) sink residues to linearly independent protected first-block character relations. There are \(2^{2n-1}-2n\) available, enough for \(n\ge2\). The [earlier gluing proof](absolute_shtuka_middle_layer_central_displacement_20261210.md) applies without change. The central involution negates the detector and tags every added half-vector by its distinct detector residue. Any fixed frame would come from the old lattice, where its differences cannot spend a protected relation. Local frames are untouched.

The binary-code Sperner bound and the integral parity bound have different domains. The latter uses multiple dyadic levels, so its even cube can be wider than a middle antichain without contradicting the former.
