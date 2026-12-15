# A four-vertex read distinguishes Rule 90 cancellation from emptiness

Use a sheared Rule 90 chart, D=1+S over F₂, with shift toward increasing column for a seed. A seed contributes at age t and displacement x precisely when x is a binary submask of t. Take two seeds a distance 2^j apart, with 0≤j<m, and observe the first R=2^m rows, without a spatial clipping boundary. Each seed contributes a Sierpiński cone with total support 3^m.

Under the existing four-vertex XOR convention, fix the cross arcs 3→1, 4→1, 2→3, 4→2. Use 1→2 iff the first cone hits, and 3→4 iff the second hits (reverse each when absent). The only possible cyclic triangles are 123 and 234: their indicators are exactly the two contributing bits. The parity of the cyclic triangle count is the Rule 90 output, while the strong four-vertex class is exactly the double hit. Thus the two even cases (absence and overlap) are distinguished by the unlabelled board itself. The two single-hit cases distinguish source from sink. This is a local reversible read of ordered contributions, not a replacement for the integer absolute-difference dynamics.

## Exact number of double hits

Write b for the displacement from the shifted seed, so the two cone conditions are b⊆t and b+2^j⊆t. Adding 2^j to b carries until its first zero bit k≥j. For the intersection all bits of t from j through k must be one; the bits of b there are then prescribed, with 1 at j,…,k−1 and 0 at k. Each remaining bit has exactly three choices for (b,t): (0,0),(0,1),(1,1). There are no intersections with overflow beyond m bits. So the number of double hits is
```
sum_(k=j)^(m−1) 3^(m−(k−j+1)) = (3^m−3^j)/2.
```
It follows that the observed XOR support is **3^m+3^j**, not 2·3^m. The two single-hit board classes each occur (3^m+3^j)/2 times. For m=3,j=0 this is 13 strong boards, 14 of each single-hit class, and 28 XOR-live cells. At fixed j the overlap approaches half of either original support. This gives a named carry-direction witness for the cancellation that a raw Rule 90 count forgets.

The count is exact for two seeds in the stated time window. With more seeds pair intersections alone do not reconstruct the XOR population; higher intersections bring additional carry marks. This does not give an upper bound on actual integer prime-gap heights.
