# The entire edge ladder is the radial spectrum of a punctured halved cube

A literal cube graph produces both edge rails by a single operation. Let \(Q_m\) be the binary \(m\)-cube, and let \(B_m\) be the adjacency matrix on the even-weight vertices, with edges at Hamming distance two. Delete the origin. Restrict the resulting adjacency to functions constant on the remaining distance layers \(2,4,\ldots,2n\), where \(n=\lfloor m/2\rfloor\). Then the \(n\) unsigned roots in \(h^2=(2u)^2\) of edge rung **\(s=m+1\)** are exactly the eigenvalues of \(mI+2B_m\) on this punctured radial subspace. The even rung's permanent signed root \(h=0\) is omitted.

In particular this gives a tridiagonal integer model, not just a real matrix with square-root weights. With rows numbered \(k=1,\ldots,n\) the unscaled adjacency quotient is
\[
(B_m^{\mathrm{rad}})_{k,k-1}=\binom{2k}{2},\qquad
(B_m^{\mathrm{rad}})_{k,k}=2k(m-2k),\qquad
(B_m^{\mathrm{rad}})_{k,k+1}=\binom{m-2k}{2},
\]
where columns outside \(1,\ldots,n\) are discarded. Each entry counts pairs of coordinates that move down, stay at the same distance, or move up. This also gives a continuant recurrence in each fixed \(m\).

## Why the graph yields both rails

Write \(A\) for ordinary cube adjacency. A two-step walk either returns in \(m\) ways or changes a pair of coordinates in two orders, hence \(A^2=mI+2B_m\) on the even half. Cube Walsh characters have eigenvalues \(m-2j\) for \(A\). Their restrictions to the even half identify the two complementary labels, so the distinct eigenvalues of \(A^2\) on that half are the \(n+1\) squares \((m-2j)^2,\ 0\le j\le n\). The spectral measure at the origin is uniform per character: for a nonzero paired absolute level the mass is \(\binom mj/2^{m-1}\), and for the central zero in even dimension it is \(\binom{m}{m/2}/2^m\). The cyclic span of the origin has dimension \(n+1\), since these masses are all positive and the distinct eigenvalues separate their projections. It is radial, hence equals the full space of functions constant on the \(n+1\) layers including zero.

In the spectral coordinates of that radial space, let \(D\) be the diagonal of squared levels, and let \(w\) be the unit origin vector, whose squared coordinates are the displayed binomial masses. Puncturing the origin is compression to \(w^\perp\). Put \(d_{\min}=0\) for even \(m\), \(1\) for odd \(m\), and \(C=D-d_{\min}I\). The compression of \(C\) to \(w^\perp\) has the same eigenvalues as the nonzero part of \(C^{1/2}(I-ww^\mathsf T)C^{1/2}\): use the common nonzero eigenvalues of \(UU^\mathsf T\) and \(U^\mathsf T U\) for \(U=(I-ww^\mathsf T)C^{1/2}\). The compression is positive definite because the unique zero coordinate of \(C\) has nonzero origin projection. Remove that coordinate on the other side and add \(d_{\min}\) back.

If \(m=2n\), the remaining levels are \(4j^2\) and the update weights are \(4j^2\cdot 2\binom{2n}{n-j}/4^n\). If \(m=2n+1\), the levels are \((2j+1)^2\) and the weights are \(4j(j+1)\binom{2n+1}{n-j}/4^n\). These are exactly four times the respective weights of the [real edge matrices](slack_seminar_edge_rank_one_random_walk_trace_gate_20261210.md) in \(u^2\). Thus the two previously distinct-looking rank-one formulas are the same puncture, distinguished only by parity of the cube dimension.

The full punctured graph adds no other new eigenvalues: the orthogonal complement of the cyclic radial space already vanishes at the origin and keeps its original squared levels, with one less dimension at each level. So the edge polynomial is precisely the new spectral factor created by the puncture, not an arbitrary subset of graph eigenvalues.
