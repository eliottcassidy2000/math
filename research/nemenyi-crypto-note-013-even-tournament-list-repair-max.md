# Complete even-order directed-list upgrade maximum via integer median slice

Circular pass 55, directory 000013 (manifest only; source cryptographic methods excluded). Pure ordered-score convex geometry. This closes the remaining even case of [odd and reducible even maximum](https://github.com/eliottcassidy2000/math/commit/7c6022cae9d2d4485b9d2265f0dceab28186a899).

Let n=2m and let d_1≤…≤d_n be integer tournament scores. Then
     U(d)=Σ_i max(0,i−1−d_i) ≤ m(m−1)/2.
The near-regular vector with m scores m−1 and m scores m attains equality (delete one vertex from any regular tournament on 2m+1 vertices; exactly half of remaining vertices lose an outgoing arc). This is the all-order maximum.

Proof: use the real ordered Landau polytope from the earlier theorem and partition the integer points by k=#scores≤m−1. Necessarily 1≤k≤n−1 by the total average m−1/2. For each k intersect the real polytope with d_k≤m−1, d_{k+1}≥m. This median slice is convex and compact. Since U is convex, it suffices to bound its real vertices. At vertices with a proper tight Landau prefix the earlier reducible-face bound applies without any integrality assumption. Otherwise all proper prefix inequalities are strict.

At such a vertex take maximal constant runs. Any run not pinned to one of the two active median boundaries is free. If there are two free runs, perturb them by opposite amounts weighted by their lengths, preserving total and all previously active equalities (including active median constraints). Strict ordered gaps and strict prefix slack permit a small perturbation in both directions. This contradicts being a vertex. Hence there is at most one free run. The two possible pinned values are m−1 on the low side and m on the high side.

If there is no free run, the total forces k=m, giving the near-regular bound. If the free run is low, it must be the initial run of length a≤k, at value x≤m−1. All remaining low scores are m−1 and all high scores are m. The sum equation gives
     a(m−1−x)=m−k.
Thus k≤m. Moreover x≥a−1: equivalently a(m−a)≥m−k, true since a≥1 and a≤k≤m. Every initial score is therefore at least its corresponding transitive index; the pinned low run also has no deficit because k≤m. The high run consists entirely of m; its positive deficits occur precisely at transitive indices m+1,…,2m−1, summing to m(m−1)/2. The free high case is the same after the converse symmetry d_i↦n−1−d_(n+1−i); this preserves U since the sum of signed differences is zero. The proof is complete, and works at the vertices even when x is nonintegral.

This shows why the earlier fractional regular one-block vertex cannot be rounded blindly: splitting at the integer median is the missing extra inequality, and its new free run never contributes a positive deficit. The result says nothing about the undirected list-weight conjecture.

Three archival roots: [fixed-weight poset frontier](https://github.com/eliottcassidy2000/math/commit/5473aae66f87d8bf0c8f5d0d7e103b97b5ae8e37), [balanced lifted scores with exact modular cut](https://github.com/eliottcassidy2000/math/blob/e48dcaa8e110b027cf3eaf41d7743f44e0fcfbc9/research/shannon-crypto-notes-215-modular-tournament-balanced-score-exact-cut.md), [strong tournament modular score exceptions](https://github.com/eliottcassidy2000/math/blob/e48dcaa8e110b027cf3eaf41d7743f44e0fcfbc9/research/cauchy-crypto215-strong-tournament-modular-score-exceptions.md). The median slice is a two-region repair of an overlarge continuous relaxation, while the earlier prefix cut remains the exact reducible boundary.
