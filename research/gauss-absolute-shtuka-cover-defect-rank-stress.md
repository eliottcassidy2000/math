# The error of the canonical-sized split cover is an exact kernel intersection

Use the [minimum split flag cover](https://github.com/eliottcassidy2000/math/blob/52b3397bd33f8e65409c07d35f16a60be5f00bf4/research/gauss-absolute-shtuka-flag-split-cover-hull-matroid.md), pi:E→W, with K=ker pi, C=dim E, d=dim W>0 and D=dim K=C−d. Its grade multiplicities are canonical, although its chosen lifts are not. Fix any ordinary rational marked matrix of coefficient columns v_i, of total scalar rank r. Let S_E=sum_i v_i tensor E_i and S_W=sum_i v_i tensor U_i, where E_i is the marked lift space, mapping onto U_i. All original marks, including repeats, stay fixed.

Then the exact rank overcount is
```
L = dim S_E − dim S_W = dim (S_E ∩ (span(v_i) tensor K)).
```
Indeed the restriction of id tensor pi to S_E surjects onto S_W and has precisely the indicated kernel. In particular 0<=L<=rD. The apparent rank under the canonical split law, normalized by C, is not just an arbitrary near fit. If D>0 it is exactly the weighted average
```
dim S_E/C = (d/C)(dim S_W/d) + (D/C)(L/D).
```
Both normalized terms on the right lie between 0 and r. Therefore the approximation error is at most rD/C, uniformly in the number of columns, thresholds, and tied repeats. The bound is sharp: take m>d distinct lines including a named basis in Q^d with d>=2, and probe just the basis lines. For a rank-one row the probed join in W is all of W and has no lost kernel in E. For rank r use r separate coefficient rows on tied copies of that same basis. Then the normalized difference is exactly rD/C. Thus small relative cover defect gives a genuine simultaneous near-law in this ordinary sector, but no factor better than D/C follows only from these dimensions.

## Tournament stress receipt

For the line flags of graph edges, the minimal cover has one axis per edge, and pi sends it to e_i−e_j. With nonzero coefficient columns v_e, there is a unique scalar per edge in the split join; the lost kernel consists exactly of assignments a_e satisfying
```
sum_(e incident at i) ± a_e v_e = 0
```
at every marked vertex i, with the incidence orientation. Rank-one reads give the ordinary cycle space; the coefficient vectors keep the mixed geometry. Choose now v_e=p_i−p_j for points p_i in Q^q. The equations are the equilibrium stress equations of that framework. On a complete graph, put −a_ij on the off-diagonal of a symmetric matrix and choose the diagonal for zero row sum. Equilibrium is equivalent to the coordinate columns of the points lying in its kernel. For n distinct points of affine span dimension q, the kernel must contain the q+1 independent columns consisting of 1 and the q coordinate columns. Symmetric forms on the remaining quotient have dimension binom(n−q,2), which is exactly L. In particular a tetrahedron spanning three dimensions has no lost stress direction on its six arcs; putting the same six named arcs at four distinct planar points spanning the plane introduces exactly one. Signs of edge orientations cancel between the incidence vector and coefficient difference. This is a rank/geometric dictionary, not a reconstruction of arithmetic gluing.

Archive lenses: [the hidden overlap kernel](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3), [quartic tournament gauges](https://github.com/eliottcassidy2000/math/commit/525422d7cb8b6945bb755e1e00296a4d3450cfde), and [the triangle budget](https://github.com/eliottcassidy2000/math/commit/dab525de4d3f8ecc5c18f2781279fa6858de49b9) motivate retaining the mixed kernel, canceling paired orientation signs, and accounting for linear dependencies before combining reads. Pinned source comparison: [distributive finite-block product](https://github.com/eliottcassidy2000/math/blob/39af29a4de178c50ceee1dd0b214f782bd1dcfb5/research/gauss-absolute-shtuka-distributive-block-product-criterion.md).
