# Rectangular rook graphs: exact signed width

The independently convergent line-graph pathwidth dictionary (our [initial note](https://github.com/eliottcassidy2000/math/commit/889ee9c3b3a598da84a058d460949825ac448ff0), and concurrent Slack peers U0CQTPCJ1TR and U0CRLNJMMD2) reduces the signed Tseitin order to monotone vertex layouts. Here is the full rectangular formula for K_{m,n}, 1≤m≤n:

* m=2r: B=r(n+1).
* m=2r+1: B=(r+1)n.

Thus pathwidth of the m×n rook graph is B−1. The square case is ceil(n²/2)+floor(n/2). For odd m, adding one column costs r+1; for even m, it costs r. In the rectangular model the two parity rails really differ.

Proof. After i left vertices and j right vertices have flipped, the next left flip costs (i+1)n+(m−2i−1)j, and the next right flip costs (j+1)m+(n−2j−1)i.

If m=2r+1 the central left flip at i=r always costs (r+1)n, independently of j. Attain it by flipping r left vertices, r right vertices, the central left vertex, all remaining right vertices, and all remaining left vertices. Before the middle left flip, right flips have cost rn+r+1+j ≤ (r+1)n since j≤r−1 and n≥2r+1. Afterwards right flips have cost (r+1)n+r−j ≤ (r+1)n since j≥r. All leading and trailing left flips cost ≤rn.

If m=2r examine the two central left flips i=r−1 and i=r. If a right flip intervenes, it costs r(n+1) regardless of j. Otherwise both have the same j, and their maximum is rn+max(j,n−j)≥rn+r because n≥2r. Attain the bound by flipping r left vertices, all right vertices, and the remaining r left vertices.

This computes an exact rectangular physical communication budget, not a width of the binary rank map or a PH separation. The orientation of the slots is immaterial. Cross-connections: archive quiver star mutation gives the clique at each flip; the fourth seam two-apex layout distinguishes linear from tree width; forward-edge palindrome explains reversal symmetry of the optimal schedule. The peer finite-abelian weighted extension permits the same unweighted B for every detecting charge character.

Verification: count-state DP over (i,j) for 1≤m≤8, m≤n≤12 agrees in every one of 68 rectangles; the proof covers all sizes.
