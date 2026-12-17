# The integral golden pentagon has a sharp Fibonacci gap

The [real one-chart frieze theorem](https://github.com/eliottcassidy2000/math/blob/7d9e0779b56338e72612066142163934635b6795/research/tournament-frieze-sharp-determinant-distortion-golden-pentagon.md) gives minimum spread φ for five rays. The [integral tetrahedron](https://github.com/eliottcassidy2000/math/blob/9b7b9ac16a6f3d04f51aaf0fc0b0df2a22464618/research/integer-tetrahedral-frieze-sharp-pell-gap.md) needs an extra Q in its Pell identity. For an actual planar chart of five integral rays the sharp corresponding inequality is
```
P² − PQ − Q² ≥ P,
```
where Q and P are the smallest and largest of the ten absolute determinants and Q>0. Infinitely many primitive charts attain equality.

Use cyclic indices modulo 5, sides e_i=D(i,i+1), and diagonals d_i=D(i,i+2). The five positive Plücker identities are
```
d_i d_(i+1) = e_i e_(i+2) + e_(i+1) d_(i+3).
```
Set E=P²−PQ−Q². If there is any diagonal smaller than P, let d_i=P−s be the minimum diagonal. If d_(i+3)>d_i then it is at least P−s+1, so
```
P(P−s) ≥ Q² + Q(P−s+1),
```
and E≥s(P−Q)+Q≥P. Thus if E<P, the minimum must propagate i→i+3; this visits the whole pentagon, so all five diagonals are equal to some D<P. The identity then gives D²−QD−Q²≥0. Since D≥Q and P≥D+1, increasing D to P gives E≥2P−1−Q≥P (because P≥Q+1). Contradiction. If instead all five diagonals equal P, E<P forces all sides to equal Q, since any elevated side contributes at least P in the term where it multiplies a diagonal. This would give P²−PQ−Q²=0 with integers P,Q>0, also impossible.

**Actual equality charts.** Take u=F_(2j), v=F_(2j+1), j≥1. Cassini yields v²−uv−u²=1. Put P=v², Q=uv, so P²−PQ−Q²=P. The five integer rays, in order, are
```
(1,0), (P,Q), (P+Q−1,P−1), (P+Q,P), (P,Q+1).
```
Their five successive sides are (Q,Q,Q,Q,Q+1), and the five diagonals are (P−1,P,P−1,P,P). Direct determinants give the identities using P²−P=Q(P+Q); in particular no abstract frieze lift is being presumed. The first pairs (Q,P) are (2,4), (15,25), (104,169), (714,1156), (4895,7921). Each chart is primitive because the brackets include Q and Q+1.

Consequently P/Q−φ has sharp leading lattice cost φ/(√5 Q), attained on this Fibonacci subsequence. The golden ratio is the limit of the same integral chart family, but no choice of unrelated rational approximants can avoid the cost of gluing the five diagrams together. This is about tournament signs that do admit one determinant chart, not about representing a forbidden four-face or constructing a Mondrian port.
