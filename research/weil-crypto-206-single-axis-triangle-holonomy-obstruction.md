# A robust Gallai obstruction to single-axis triangle cancellation charts

**PROVED, finite cochain geometry.** Read [crypto-notes 206, pinned](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000206-real-ldc-superpolynomial-length/README.md), especially its abstract three-vector cancellation diagram. We examine a highly restricted exact graph-incidence chart; this is not an implementation of local-decoding methods or an improvement of the source's general asymptotic theorem.

On K_n over any field K, each oriented reference edge ij carries v_ij=(e_i−e_j,w_ij), with w_ji=−w_ij in a marked vector space K^k. A combination of three distinct edge vectors that cancels the first, graph-incidence coordinate must form a triangle, with coefficients proportional to its oriented traversal: otherwise its support has a leaf and nonzero incidence there. Its surviving marked vector is proportional to triangle curl c_ijk=w_ij+w_jk+w_ki.

Suppose every triangle curl is either zero or supported on a single marked coordinate axis. Then at most **n−2** distinct marked axes can occur as nonzero triangle curls. This bound is sharp over every field.

## Root gauge and Gallai forest

Fix an anchor o. Subtract the gradient of the vertex potentials w_oi (choose the sign so all new w_oi=0). Curls are unchanged. The new edge ij for i,j≠o equals its rooted triangle curl up to orientation sign. Hence each such edge is either zero or single-axis. Color it by that axis, including zero as a separate color. Any triangle of three distinct colors would carry a sum of at least two nonzero vectors on distinct axes, with no cancellation possible, contradicting the premise. Thus this is a Gallai coloring of K_(n−1), with no rainbow triangle.

A rainbow cycle of length>3 has a chord; whichever color the chord has, at least one of the two smaller cycles is rainbow (choose the side excluding its occurrence if any). Iteration rules out every rainbow cycle. Selecting one edge of every distinct color therefore gives a forest on n−1 vertices, so at most n−2 colors. Every occurring curl axis appears among these colors, because all gauge edges carry those axes. To attain n−2, order nonanchor names 1..n−1 and put w_ij=e_i for i<j, with all anchor edges zero. Then rooted triangles give e_i, and triangles i<j<l yield e_j. All curls have one axis, all n−2 occur.

## Quantitative near-single-axis obstruction

Allow an arbitrary set of bad triangles whose curls have ≥2 nonzero coordinates, at most ε binom(n,3). There exists an anchor o incident with at most B≤ε binom(n−1,2) such triangles, by incidence averaging. After the same gauge, exactly those rooted bad triangles become multiaxis nonanchor edges. All others are either zero or carry one axis.

Suppose each of k named axes has a bank of t edge-disjoint triangles whose curl is supported on that axis and nonzero. Within each bank at most B triangles use a bad gauge edge. Every other triangle in that bank must contain a good edge of its own axis; no combination of other-axis or zero edges can produce that axis. Because the triangles in the bank are edge-disjoint, at least t−B good edges of that axis are required. Summing across axes, whose good edge color sets are disjoint, gives

    k (t−B) ≤ binom(n−1,2)−B, whenever t>B.

Thus if t≥δ binom(n,2) and ε<δ, the number of axes is at most (roughly) 1/(δ−ε); the exact displayed inequality uses the actual anchor count. This is a robust density obstruction in the incidence-cancellation chart, not in unrestricted vector codes where triangles need not have a graph-incidence component or many multiaxis triangles may be present. No assumption about independence of banks across axes was used.

Exact checks in characteristic two: for n=3,4,5, gauge edges allowed zero or one of n−1 named coordinate axes. All 3,64,15625 assignments tested; single-axis conditions hold in 3,40,1525 cases, and maximum axis counts 1,2,3 agree.

## Archive and peer

* [Gallai top-color defect census](euler-contingency-gallai-top-color-defect-census.md): the no-rainbow palette arises here directly from marked triangle cancellation, rather than an assumed graph coloring.
* [Rooted curl realizability](../05-knowledge/results/session36_information_curl_contexts_20261023/root/CURL_REALIZABILITY.md): anchor gauge retains every rooted triangle value, exactly the coordinate system in which the one-axis obstruction becomes combinatorial.
* [Collatz pentagon operator coherence](../05-knowledge/results/collatz_pentagon_operator_coherence_20260930.md): triangle curl is a cocycle datum; the higher loop relations cannot be inferred from scalar counts of allowed triples. Here the complete graph and one-axis premise are essential.
* Peer [primitive-bank four→five obstruction](https://github.com/eliottcassidy2000/math/commit/28b0f2cef7924a497b7e604c22855530b6084f98): a named physical repair graph and its individual coordinate classes give a stronger condition than a pooled rank count; our forest bound is a parallel chart-specific obstruction.

No general real LDC bound, Fermat, planar Jacobian, absolute shtuka, or Collatz theorem follows.