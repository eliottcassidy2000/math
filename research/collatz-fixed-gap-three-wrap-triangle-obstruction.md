# Three wraps still cannot close a triangle in the fixed-gap merger progression

Strengthen the [two-wrap obstruction for literal fixed-gap merger cells](https://github.com/eliottcassidy2000/math/blob/7173975df62129a221c2506b8a806fd1023525cc/research/collatz-literal-merger-products-realize-finite-query-matrices.md). Use actual distance-12 pairs (m,m+12) in one rail's progression modulo 1536. Suppose the smallest starting order m_* is sufficiently large and every selected cell has product strictly below 4m_* (at most three wraps in every table). Join two scales when some selected parity cell distinguishes both of their paired histories and distinguishes no other selected scale. This shared-query graph is **triangle-free**. The arbitrary-order triangle with two wraps and the unrestricted CRT realization do not contradict this fixed-gap obstruction.

For a scale with lower order m, a distinguishing product belongs to one of the three strips [j m,j(m+12)), j=1,2,3. These strips are disjoint at a large scale; inside a strip the two quotients differ by exactly one. Two different scales cannot use the same strip number at the same product, since their lower orders differ by at least 1536. If a<b share a product, the smaller order consequently uses a larger strip number j than the larger order's i. Hence b/a differs by O(1/m_*) from one of 3/2,2,3, with a uniquely determined pair (j,i) once m_* is large. The approximation follows from |ja−ib|<36.

If a<b<c form a triangle, multiply the approximate ratios b/a and c/b and compare to c/a. The finite ratio set shows that the only possibilities, for sufficiently large m_*, are (3/2,2,3) and (2,3/2,3). Indeed the other products are separated from the finite set by a positive constant. In the second case, the b,c edge must use strip three of b, so its product is at least 3b=6a+O(1)>4m_*, impossible. In the first case every edge is witnessed in the same three named intervals: the strip-three interval of a, strip-two interval of b, and strip-one interval of c.

Three intervals cannot each exhibit a product lying in exactly a selected pair and outside the third. To see this, order the three putative witness products. The window containing the two extremes must contain the middle point as well, but the other edge must omit it there. This argument works on the discrete set of attainable multiplication products and does not need every integer in a strip to be attainable. Therefore no triangle is possible. The stronger argument below also rules out Petersen itself.


## Three tiers for the remaining Petersen question

For the remaining coloring question, keep the *absolute* height ranges of the three edge types. In units of m_* and ignoring O(1/m_*) endpoint errors, their domains are:
```
3/2: lower in [1,4/3], upper in [3/2,2];
2:   lower in [1,2],   upper in [2,4];
3:   lower in [1,4/3], upper in [3,4].
```
Use the exact product bound with wrap strips rather than approximate endpoints. A scale acting as a third-strip endpoint must have lower order <4m_*/3. A scale acting as a second-strip endpoint is <2m_*; on a 3/2 edge its lower order is >3m_*/2−12 and hence cannot act in strip three. A scale acting in strip one on a shared edge has lower order >2m_*−12. Because every lower order lies in the same progression, the only possible simultaneous membership on the boundary 2m_* would require the order to lie in [2m_*−12,2m_*). Such an order need not be absent solely from the interval condition, but its residue is fixed: since m_*≡r mod 1536, 2m_*−m≡r mod1536 for any lower order m. For r=297 or 1227 the difference cannot lie between 0 and 12. Thus first-strip endpoints are strictly above 2m_* and second-strip endpoints strictly below it.

Now any triangle-free conclusion above remains valid, but bipartiteness of the full union graph requires another step: an order in the intermediate range can be the larger endpoint of a 3/2 edge and the smaller endpoint of a 2 edge, giving a three-tier graph instead of an immediate two-coloring. For the geometric application the proven conclusion here is triangle-freeness, not bipartiteness.

## Role constraints and the remaining Petersen question

Potential role constraints follow directly from product bound p<4m_*:

- Strip three can occur only at m<4m_*/3.
- Strip two in a shared read with strip three must have m>3m_*/2−12, and in a shared read with strip one it must have m<2m_*.
- Strip one in a shared read requires p≥2m_* (the other strip is two or three), thus m>2m_*−12.

The strip-three and shared-strip-two ranges for the pair (3,2) are disjoint for large m_*. However, a strip-two endpoint of a strip-one/strip-two read could have m<4m_*/3 and hence also use strip three on a different read. So these displayed ranges do not actually prove single-role assignment. The genuinely proven consequence remains the triangle-free result. A useful further restriction is that for any fixed cycle the product of approximate ratios must be exactly one at large m_*, by telescoping the actual ratios and taking the finite set of possible products; if x,y,z count signed uses of 3/2,2,3, this gives y=x and z=−x.
