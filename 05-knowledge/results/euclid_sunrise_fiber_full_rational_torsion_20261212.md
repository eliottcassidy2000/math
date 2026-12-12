# Full rational torsion of the repeated-product sunrise fiber

For rational T>9 consider the smooth cubic
```
(x+y+z)(xy+xz+yz)=Txyz
```
with origin (0:0:1). This extends [Shannon's positive torsion criterion](https://github.com/eliottcassidy2000/math/blob/a3d6acc85a16fc982f941404c1ba8a2dcb33ee0c/05-knowledge/results/shannon_shared_crt_sunrise_positive_rational_torsion_20261212.md) to all signs. It is an exact torsion test, not a rank test or a solution of the integral-lift problem.

Let s=sqrt(T) when this is rational. The following conditions are mutually exclusive:
```
E:  (T−9)(T−1) is a rational square.
G+: s is rational and (s−3)(s+1) is a rational square.
G−: s is rational and (s−1)(s+3) is a rational square.
```
If E holds, the full rational torsion group is Z/2 × Z/6. If G+ or G− holds, it is cyclic of order 12. If none hold, it is the cyclic boundary subgroup of order 6. Of the six extra points in an enlarged group, all are positive projective lifts for E or G+, whereas none are positive for G−.

## Extension of the tangent test to all signs

Shannon proved that the six boundary points form a cyclic subgroup G of order 6 and that a rational point is torsion exactly when its tangent meets G at the third intersection, by Mazur and the chord-tangent rule. Off the axes, S=x+y+z and the three coordinates are all nonzero. The signed-point tangent test F_x=F_y gives x²=y² from the same derivative formula. The branch x=−y gives T=1, excluded. The coordinate-vertex test gives z²(1/x+1/y)=x+y, and x+y is nonzero for the same reason. This gives z²=xy without needing positivity. Thus every off-boundary torsion point has either two equal coordinates or a geometric relation after a permutation.

For equal coordinates use (1,1,t); T=5+2(t+1/t), which requires t>0 for T>9. The quadratic discriminant is a square exactly in case E. There are two distinct reciprocal ratios and three placements for each, giving six points. At least one is fixed by the x,y swap, which is negation, and so is an additional nonzero point of order two. This excludes cyclic order 12.

For a geometric relation use (t,1,1/t); T=(1+t+1/t)². If t>0, then t+1/t=s−1, giving G+. If t<0, then t+1/t=−s−1, giving G−. Each admissible case gives six permutations of an unordered projective triple, with t and 1/t producing the same set. None are fixed by the x,y swap, since the three entries are distinct and nonzero. Together with the six boundary points they already exhaust any of Mazur's enlarged options, so no extra order-two points are possible and the group is cyclic 12. Two different conditions would give at least eighteen distinct torsion points, impossible.

For example T=10 is E and T=49/4 is G+. As an explicit signed geometric example take t=−5, which gives T=441/25 and G−, with six extra points of mixed sign. Positive rational lifts on a G− level, if any, would have infinite order.
