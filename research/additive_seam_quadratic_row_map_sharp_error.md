# Sharp additive seam repair among quadratic row maps

Start with the additive-address edge ij labeled h=i+j in both rows. A row sign is a covector l_i; an edge is good when (l_i+l_{i+h})(h)=1. The row-map degree means the maximum Boolean algebraic degree of the e coordinates of i↦l_i. Put q=2^e, e≥3.

**The exact smallest number of bad edges among row maps of degree at most two is q(q/8−1)/2.** Thus the sixteen-row bound extends in this class to 48 bad comparisons at 32 rows and 224 at 64. This is not a claim about arbitrary higher-degree row maps.

Write l_i as a quadratic part, a linear part and a constant. In any fixed direction h the edge bit is affine in i,
`(l_i+l_(i+h))(h)=L_h(i)+f(h)`,
with f a Boolean polynomial of degree at most three and f(0)=0. To see this expand the derivative of a quadratic coordinate i_j i_k as i_j h_k+i_k h_j+h_j h_k, then evaluate the resulting covector on h. Each coordinate of h↦L_h is a polynomial of degree at most two; also L_h(h)=0 since opposite ends of the same edge read the same edge bit.

* If some L_h is nonzero, a nonzero coefficient polynomial of degree at most two is nonzero in at least q/4 directions. Every such direction has q/4 bad edges, because the affine edge bit is balanced over i and each unordered edge is counted twice. This branch costs at least q²/16.
* Otherwise every direction has a constant reading, and 1+f is a nonzero Boolean polynomial of degree at most three, nonzero at zero. Its support contains at least q/8 addresses. Discard zero, which is not an edge direction: the remaining bad directions contribute at least (q/8−1)q/2 edges.

The elementary weight bound used twice is that a nonzero multilinear Boolean polynomial of degree ≤d has at least 2^(e−d) ones for d≤e. Induct by splitting at a variable. If the two restrictions differ, their difference has degree at most d−1 and wherever it is one at least one restriction is one. If they coincide, double the lower bound from one restriction (or use the trivial bound in the boundary case e=d).

The second bound is attained. Use only the first three coordinates and take
```
l_i(h) = Σ_j i_j h_j + Σ_(j<k) i_j h_k
         + i₁i₂h₃ + i₁i₃h₂ + i₂i₃h₁       (indices 1,2,3).
```
The coefficients in i of its edge derivative cancel in pairs. The constant left is the sum of all seven nonempty squarefree monomials in h₁,h₂,h₃, so the edge is good exactly when that three-bit address is nonzero. The bad edges are precisely inside the q/8-sized fibers of that projection. In the [dual tiling normalization](https://github.com/eliottcassidy2000/translations/commit/714be8301e7530e3bb80ab3db1b3beed060ae4e8), multiply the exact edge error by four for squared covering error.
