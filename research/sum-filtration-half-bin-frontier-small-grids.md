# The two exceptional half-bin frontiers at grid sizes two and three

The [half-bin theorem](https://github.com/eliottcassidy2000/absolute-shtuka/blob/636f3765426453eb517a4896d4f4cbf245d9fb35/research/nemenyi-sum-filtration-half-bin-two-seam-frontier.md) covers k≥4. Here are the complete missing frontiers for thresholds 1±1/(2k) with independent k×k cell counts and uniform marginals. Work in units 1/(2k²) of mass, so a coarse cell has quota 2 and each half-bin on either axis has capacity k. Let X,Y be the two scaled jumps.

* k=2: X,Y≥0 and X+Y≤6. Thus the physical total cap is 3/4.
* k=3: X,Y≥0, X,Y≤10, 5X+3Y≤56, and 3X+5Y≤56. The top corner is (7,7), hence the physical total cap is 7/9. Each one-seam maximum is 5/9, but the other seam then gets at most 1/9.

Use the segment mesh: on each seam-cell segment choose the indicated mass uniform along the segment. Provided all half-bin and cell budgets hold, fill residual quotas by distributing each bin's unused marginal in proportion to the unused cell quotas, then taking a normalized product within each cell. This adds no seam mass. Thus the segment constraints give both necessary and sufficient inequalities.

For k=2 the six segment variables, in order a,b,c,d,e,f, correspond to the segments (lower 00, lower 01, upper 01, lower 10, upper 10, upper 11), where the digits are coarse row and column. The budget graph is the 6-cycle a–c–b–f–d–e–a with capacity 2 on every adjacent pair. Summing a perfect matching gives the total cap. Filling only the three segments of one seam attains 6, so convexity and the zero board give the full triangle.

For k=3 order the segment variables as
(a,b,c,d,e,f,g,h,i,j) = (lower 01, lower 02, upper 02, lower 10, lower 11, upper 11, upper 12, lower 20, upper 20, upper 21).
The shared-cell constraints are b+c≤2, e+f≤2, h+i≤2. All variables are ≤2, so X,Y≤10. Write the four outer deficits A=2−a, D=2−d, G=2−g, J=2−j and set T=14−X−Y, the sum of all seven cell deficits. The half-bin bounds b+g≤3, h+j≤3 and e+g,e+j≤3 imply
`X−7 ≤ G+J+min(G,J)−A−D ≤ 3T/2.`
This gives 5X+3Y≤56; reflection gives the other inequality. To attain the entire sloping edge from (7,7) to (10,2), use a=d=2, g=j=2−t, b=e=h=1+t and c=f=i=1−t, with 0≤t≤1. Every cell quota and half-bin bound is met. For example the remaining half-bin pair bounds a+c,a+f,d+f,d+i≤3 follow directly from c=f=i=1−t. Reflect to attain the other edge, and reduce selected loads to get the two coordinate vertices and the origin. Convexity closes the polygon.
