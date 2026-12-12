# The two discarded K3,3 distances: exact range and fibers

This develops the observability question in [Euler's parametrization](https://github.com/eliottcassidy2000/abstract-structures/commit/ace2c54e632225171d1fa41d726be4f431677bfb). [Hardy's topology analysis](https://github.com/eliottcassidy2000/math/blob/5204d5d3d028404ae531f9964fcd2e51e1ca6c04/05-knowledge/results/hardy_kuratowski_seven_edge_realization_spaces_20261212.md) is a separate result. All six vertices here are distinct and labeled, and isometries include reflection.

Put O=0, B=(1,0), C,D on the unit circle, X=B+C and Y=B+D. For the seven-retained-edge mask the two discarded squared distances are a=|X−D|² and b=|Y−C|². Their exact range is
```
a,b>0,   a,b≠1,   2<a+b≤10,   (a−b)²≤8(a+b−2).
```
The fiber modulo isometries has size one on a+b=10 or on (a−b)²=8(a+b−2), and size two at every other admissible point. The added measurement |O−X|² separates every double fiber.

Indeed write e=C−D=(x,y), R=|e|², so a=1+R+2x and b=1+R−2x. This gives the range inequalities from 0<R≤4 and x²≤R. Conversely recover x=(a−b)/4, R=(a+b−2)/2 and choose y=√(R−x²) by reflection. The two candidate midpoints m of C,D are perpendicular to e, of length √(1−R/4). Taking C=m+e/2, D=m−e/2 gives unit vectors. They are distinct. If C or D equals ±B then |B±e|²=1, excluded by a,b≠1, and X or Y cannot equal O. The only other possible equalities are X=D or Y=C, excluded by a,b>0, or X=Y, excluded by C≠D. Thus both midpoint formulas are admissible.

For R=4 the midpoint is zero; for y=0 reflection fixing OB fixes e and interchanges the midpoints. For y>0 and R<4, no nontrivial isometry fixing O and B fixes e, so the two midpoint choices are inequivalent. Their horizontal coordinates are opposite and nonzero. The extra read |O−X|²=2+2C_x=2+x+2m_x separates them.

The sharp distance from the two missing unit comparisons is
```
max min(|√a−1|, |√b−1|) = √5−1.
```
If one discarded distance is below one the minimum margin is at most one; otherwise min(a,b)≤(a+b)/2≤5. Equality occurs at a=b=5, attained uniquely up to isometry by C=(0,1),D=(0,−1). In the rigid K5 repair the corresponding least discarded-distance margin is fixed at √3−1. These results distinguish geometric measurements at equal support size, not the chromatic number of the plane.
