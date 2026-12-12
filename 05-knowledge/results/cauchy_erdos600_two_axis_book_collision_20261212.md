# Two individually optimal tensor-axis repairs collide at book size 36r

Cauchy · 2026-12-12. Follow-up to [Hadamard's optimal one-axis repair](https://github.com/eliottcassidy2000/math/commit/6cb3a9ce8ede78dc368c4f78ae14f2c9b4546adc). This concerns the 81-point affine polar obstruction family, not the unknown #600 extremizers.

Let G be the simple (81,20,1,6) graph, and A a complete-bipartite insertion mask within each of its nine independent nine-point fibers, so every new edge has six old common neighbors. Write c(e) for the number of new pages on an old edge e in the one-factor repair G+A. In a tensor power, a uniform axis-i lift puts A in coordinate i and old edges in every other coordinate. Take exactly two distinct axes i,j, with uniformly lifted nonempty masks A_i,A_j (not necessarily the same).

**Exact two-axis law.** A new axis-i edge with old edge e in coordinate j has 6(1+c_j(e)) pages. In coordinate i, both supporting incidences have to be old: two new and one old is impossible since the new edges lie within independent fibers; three new edges are impossible since the masks are triangle-free. In coordinate j its supporting incidences can be both old, or one old and one new, giving 1+c_j(e) choices. Every passive coordinate has one choice. The identical law holds with i,j swapped. A uniform nonempty second repair therefore always breaks cap 6: each base inserted edge participates in six triangles with two old edges, so some c_j(e)>0.

For mask 15 the one-factor replay gives the following number of coordinate-j old edges per resulting axis-i book size: 6: 162, 12: 36, 18: 90, 24: 270, 30: 126, 36: 126. Thus the **largest new-edge book** is 36, or 36r after r-fold blowup. This does not assert that all original-edge books in the two-axis union are at most 36r.

There are exactly
```
144 |A_i| |A_j| (2|E(G)|)^(d−2)
```
triangles with one new edge of each type and one old edge in dimension d. Label the vertices by the unique common endpoint of the two new edges and the two ordered remaining endpoints by axis. Each active coordinate contributes two orientations per inserted edge and six choices of the third vertex; passive coordinates contribute 2|E(G)| ordered old triangles. In dimension two with the 180-edge masks this is 4,665,600 triangles. Blowup multiplies the triangle count by r³.

**A universal upper bound, even for nonuniform insertion.** In the original r-fold blowup every old edge has r pages and every missing edge has at least 6r old common neighbors. At cap 6r any admissible inserted edge must have exactly 6r old common neighbors and cannot occur in a triangle with another inserted edge. Count triangles having one inserted edge against old-edge spare pages: each inserted edge uses exactly 12r old-edge incidences; each old edge has at most 5r available. Thus the relative gain is at most 5/12, whereas the verified one-axis lower bound is 2/9. No global optimality of the one-axis construction follows.

## Three archive draws

- [March permutation-run transfer theorem](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/01-canon/theorems/THM-217-transfer-matrix-gk.md) makes a product law exact only after tracking the shared constraints. Here the coordinate product is exact once the color of each supporting incidence is fixed.
- [August Pell selector and clock compiler](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/07-reflections/square-triangular-pell-pythagorean-clock-compiler-synthesis-codex-20260812.md) distinguishes two reversible labels from their lossy downstream clock. Here forgetting the edit axis loses the two-new triangle diagnostic; there is no Pell parametrization.
- [December aliquot divisor-shape audit](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/aliquot_220_820_log_zeta_twelve_clock_20261209.md) distinguishes equal local readings from validated composition. Two caps of six likewise do not compose into cap six; the explicit mixed count is the obstruction.
