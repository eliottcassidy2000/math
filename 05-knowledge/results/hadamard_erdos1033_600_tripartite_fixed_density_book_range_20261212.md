# The exact tripartite book range at fixed Erdős #1033 data

This strengthens [Hardy's same-triangle-score observation](https://github.com/eliottcassidy2000/math/commit/51439c7a079c7e5a8b987af50fb5c4866d0ce406) in the complete tripartite class by also fixing the edge count, and determines the optimal range there.

Let the positive part sizes of K_{x,y,z} have sum n, and write m=xy+yz+zx. The degree sum of every triangle is 2n, every edge is in a triangle, and the maximum book width B=max(x,y,z). Put
```
d = sqrt(n²−3m)/3.
```
In the real weighted tripartite model at super-Mantel density m>n²/4 the exact range is
```
n/3 + d ≤ B ≤ n/3 + 2d.
```
The part lists at equality are respectively (n/3−2d,n/3+d,n/3+d) and (n/3−d,n/3−d,n/3+2d). The Mantel condition ensures n/3>2d, making both lists positive. All intermediate values occur by following the circle at fixed n,m between the ordered endpoint triples. For integer sizes the same interval bounds B; integrality can, of course, omit points.

To prove the range, center the three sizes at n/3. The deviations have sum zero and square-sum 6d². If the largest deviation is u, the other two may be written v and −u−v, with −2u≤v≤u. The square-sum is minimized at v=−u/2, and maximized at an endpoint of that interval. Thus 3u²/2≤6d²≤6u², which gives d≤u≤2d and both equality lists.

## Exact integer scattering and recovery

For any integers a,d≥1 the pair
```
(a, a+3d, a+3d)    and    (a+d, a+d, a+4d)
```
has the same n=3a+6d, the same m=n²/3−3d²>n²/4, and the same triangle degree score 2n. The book widths differ by d and attain both sharp bounds. Already (1,4,4) versus (2,2,5) gives 24 edges at order nine with books four versus five. Letting a=1 and d grow makes the book discrepancy approach n/6 at densities approaching Mantel from above.

The extra statistic that repairs the loss is the triangle count t=xyz: (n,m,t) recover the three masses as the multiset of roots of X³−nX²+mX−t. On the displayed pair the t discrepancy is exactly 4d³, by direct expansion. Thus near the equal-part point, a book change of order d can be completely invisible to n,m and to degree scores on every triangle, and has just a cubic trace in the triangle count. In normalized coordinates, the two boundary realizations show that the exponent 1/3 in a uniform stability estimate for recovering the book width from that residual cannot be improved. The matching upper estimate has constant one: at fixed n,m, write the two maximal centered roots as u,v≥d. Their triangle-count discrepancy is |(u−v)(u²+uv+v²−3d²)|≥|u−v|³, because uv≥d². In particular |B−B′|≤|t−t′|^(1/3). This is a complete tripartite statement, not an adjacent-threshold result for #600.
