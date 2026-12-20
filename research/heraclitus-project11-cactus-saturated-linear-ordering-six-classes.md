# Unequal cactus prices: six inverse-saturated classes via tournament orders

Fix K>1 and positive normalized class weights v_1,...,v_m. In the [compressed cactus selector](project11-cactus-global-distortion-exact-logarithmic-mean.md), let T have diagonal 1, entries ≥1 and all rectangular cross-ratios in [1/K,K]. The score is min_j sum_i v_i T_ij. Call it **inverse-saturated** if T_ij T_ji=K for all i≠j.

**Theorem.** For 2≤m≤6, the exact inverse-saturated optimum at the *given* v is the unique positive R satisfying

    product_i (1+(K−1)v_i/R) = K.

In particular, even optimizing the unequal weights on this whole face cannot beat the rotating bound. This is not confined to matrices gauge-equivalent to circular prices. The same fixed-weight bound holds at any size if the anchored fractional tournament below lies in the linear ordering polytope. No restriction on unsaturated squares follows from this theorem.

## A tournament after cutting at a named edge

Set d_ij=log_K T_ij. The cross-ratio gives A_ijk=d_ij+d_jk−d_ik≤1. Inverse saturation gives A_ijk+A_ikj=1 for distinct i,j,k, so 0≤A_ijk≤1. Anchor at vertex 0 and put h_ij=d_ij+d_0i−d_0j. Then h_0j=0 and h_j0=1 outside the diagonal. Off the anchor, h is a fractional tournament: h_ij+h_ji=1, 0≤h_ij≤1, and every directed triangle sum belongs to [1,2]. Conversely these constraints imply the cross-ratio constraints: a rectangular difference is a difference of two triangle slacks with a common intermediate arc, including repeated indices (their slacks are 0 or 1). This converse describes the log array up to diagonal gauge, before imposing the nonnegative normalized prices.

With at most five unanchored vertices, [Grötschel–Jünger–Reinelt, §4, p. 58](https://www.zib.de/userpage/groetschel/pubnew/paper/groetscheljuengerreinelt1985c.pdf#page=16) identify this relaxation with the convex hull of transitive tournaments. The one-vertex case is trivial. Restore the anchor as the last vertex of each order (an arc indicator is 1 from earlier to later). Thus h is a convex combination of 0/1 order matrices on m names, all with the diagonal 0. Anchor normalization is what raises the usable cutoff from five to six classes. For example, a strict mixture of two distinct anchored orders is not one gauged circular matrix: its intermediate anchored comparisons are neither 0 nor 1.

## Convexity in log prices, and an attainable certificate

Let B(g) have entries v_j K^(g_ij). It is positive, and B(h) is diagonally similar to B(d). The score is at most the Perron root of B(d): multiply the column inequalities (v^T B(d))_j≥score·v_j by the positive right eigenvector and sum. The Perron root is log-convex in g. Indeed, for g=sum_a t_a g^a and positive right eigenvectors x^a, put x_i=product_a (x_i^a)^(t_a). Apply generalized Hölder to the row sum of B(g)x to obtain its coordinatewise bound by x times the weighted geometric mean of the Perron roots. The positive-vector bound then follows by multiplying by a positive left eigenvector.

For a 0/1 order matrix, relabel the classes in their order. For a positive left eigenvector written v_i y_i, its equations are

    R y_j = K sum_(i<j) v_i y_i + sum_(i≥j) v_i y_i.

Subtract consecutive equations, and append the terminal equation at j=m+1 with y_(m+1)=K y_1. The result is y_(j+1)=y_j(1+(K−1)v_j/R), including the last index. The product formula follows and is independent of the permutation of the weights. Conversely start with y_1=1 and this recurrence at its unique root. The telescoping difference R(y_(m+1)−y_1)=(K−1)sum_i v_i y_i verifies the first eigenvector equation, hence all of them. Since 1=y_1<...<y_m<K, the gauged price T_ij=K^(1[i<j]) y_i/y_j has diagonal 1, entries ≥1, and the same cross-ratios and inverse saturation. Every column has weighted cost exactly R. This is the [uneven-clock construction](https://github.com/eliottcassidy2000/math/blob/ece38c41824a0fa30478500bdfe9b0bc62584f51/research/gauss-project11-unequal-circular-price-spacing-sharp.md); the new upper bound extends it to fractional orders. Strict concavity of log(1+c v) for fixed c>0 gives R≤(K−1)/(m(K^(1/m)−1)), strict unless all weights agree. As a separate arithmetic sanity check, 150 deterministic choices of positive weights, K and class count 2 through 6 reproduced equal column costs to 4e−15 floating error. No numerical test is used in the proof.

## The unrestricted quadrature envelope is never attained at finite m≥2

This is independent of saturation. In [Gauss's quadrature proof](https://github.com/eliottcassidy2000/math/blob/a6a3391b4e1cc3c4aa884fa1de8050f0af33605f/research/gauss-project11-finite-unequal-price-quadrature-bound.md), equality in the averaged row bound would force every positive-weight centered row to have exponential moment Q_m. The optimal partition has unique, strictly increasing positive widths, so every row must order the same named weights in that same order. Moreover each row must equal its step majorant: the positive-part comparisons integrate with strictly positive density for the exponential, so a strict comparison at any point makes the expectation strict. Its unique zero entry must therefore be the last slot. But the centered matrix has zero diagonal, so the last slot would have to be a different name in every row. Contradiction. If some class weights vanish, retain only positive-weight columns: the score can only increase and is bounded by Q_l<Q_m for l<m because splitting an interval strictly improves the right sum. The feasible family with weights on the closed simplex is compact (inverse ratios bound entries by K), so there is a strict gap even at the supremum. This argument does not identify its size or settle the unrestricted finite-m optimum.

The first obstruction to using triangle inequalities alone in the saturated proof occurs at seven classes: six unanchored vertices already require additional inequalities such as the Möbius ladder facets in the cited source. That marks failure of this convex-hull certificate, not evidence of a price exceeding rotation. These are finite selector costs, not an integral gluing theorem or a reconstruction of absolute shtukas.
