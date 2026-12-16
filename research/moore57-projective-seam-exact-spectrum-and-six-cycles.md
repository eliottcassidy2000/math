# The 2,793-vertex projective seam has an exact six-eigenvalue spectrum

Assume the conditional [projective-plane equality configuration](https://github.com/eliottcassidy2000/math/blob/f944f209f85abd9a3ca8328253272da942dc58ec/research/moore57-projective-plane-seam-resolvable-steiner-343.md) in Moore-57. On the 2,793 anti-flag vertices X, induced adjacency C is 48-regular and its spectrum is

    48^1, 7^1274, (-8)^1064, (-1)^342, (-1+sqrt(7))^56, (-1-sqrt(7))^56.

In particular this seam has exactly 24,131,520 pentagons and 929,454,540 hexagons. This prices short-cycle closure in a specified equality chart, not in an existing Moore-57 graph.

Let P,L be the 2793×57 point and line class indicator matrices on X, M the 57×57 projective incidence matrix with points as rows, and B the 343×2793 incidence matrix from the remainder Y to X. Each X vertex (p,l) has one neighbor in class p' iff p' differs from p and does not lie on l; for different p' the unique shared neighbor of (p,l) and p' lies inside the plane exactly if p' lies on l. The dual rule gives

    CP = J − P − LM^T,     CL = J − L − PM.

On mean-zero coefficient vectors u,v, C on Pu+Lv acts as (−u−Mv,−v−M^Tu). In this space P^TP=L^TL=49I and P^TL=J−M; the operator norm of M on mean-zero vectors is sqrt(7) since MM^T=7I+J. Thus the two 56-dimensional coordinate spaces inject jointly, yielding the two eigenvalues −1±sqrt(7) with the indicated multiplicities.

The Y–X block of A²+A=56I+J gives BC+B=J. The Steiner design identity BB^T=56I+J shows that B^T applied to mean-zero vectors contributes all 342 modes at −1. They are orthogonal to both class spaces because BP=BL=J. A vector orthogonal also to constants and all these spaces extends by zero off X; its adjacency image is zero off X (the missing entries there are P^T,L^T,B). Therefore the remaining 2338-dimensional space inherits just 7 and −8 from the whole adjacency. Zero trace determines their multiplicities.

Since C has girth at least five, tr(C^5)/10 counts pentagons. From tr(C^6) subtract the tree-backtrack count 2793*48*(5*48²−6*48+2), then divide by 12 for hexagons. The five Dyck patterns in the universal tree give this backtrack expression. A missed 5-cycle cannot contribute to a closed six-step walk: there is no one-step loop. The resulting integer counts describe the seam rather than the [maximal-coloring induced halves](https://github.com/eliottcassidy2000/math/blob/d26e0e4fbad2e05b6a97ba48f641859f459fb1b0/research/moore57-perfect-coloring-pentagon-ledger-and-spectral-pairing.md).
