# Uniform spine choices can reverse a named covariance twice

The [weak common-tilt law](erdos-private-page-matching-tilt-shortest-path-covariance.md) detects the short-distance sign, while [the switching formula](https://github.com/eliottcassidy2000/abstract-structures/blob/865cf0ac54beabf543647d90b039953402775f67/research/moonshine-named-page-covariance-exact-alternating-components.md) permits competing parities under stronger rewards. Even with **uniform** choices at each vertex and one common reward, the sign can change twice: negative, then positive, then negative.

Use the eight-vertex spine with labeled edges
```
01, 02, 04, 13, 15, 16, 23, 56, 57, 67
```
and observe mutual pages 02 and 57. Let the common reward be 1+t with t>0; set u=t/72. The matching polynomial weights in these u units are respectively
```
6, 12, 24, 9, 6, 6, 18, 8, 12, 12
```
because the uniform mutual probability on ij is 1/(degree(i)·degree(j)). Let A be the matching polynomial of the full graph, B the one with the endpoints of 02 removed, C the one with the endpoints of 57 removed, D the one with all four removed. The factor controlling the covariance sign is AD−BC: each derivative with respect to a named matching activity removes its edge's endpoints. The positive reward derivatives and the positive squared normalizer do not change its sign.

The exact coefficient lists (constant term first) are
```
A: 1, 113, 3864, 40608, 62208
B: 1,  53,  432
C: 1,  75, 1188,  2592
D: 1,  15
```
They can be reproduced by deleting a vertex v: Z_H=Z_{H−v}+u·sum_{vw in H} w'_{vw} Z_{H−{v,w}}, with the integer weights w' above and Z_empty=1. Thus
```
AD−BC = t²(-72 + 17t + 8t² − t³)/10368
       = t²(9−t)(t²+t−8)/10368.
```
The two physical rewards where the covariance vanishes are (1+sqrt(33))/2 and 10. The first sign is negative, in accord with the shortest line-graph distance three.

Even a five-vertex uniform example gives one reversal: take a triangle and add one pendant page at each of two vertices. For the pendant pair the signed sum in the switching identity is x_a x_c(x_{AB}−x_{AC}x_{CB}), with the triangle's pendant-bearing vertices A,B of degree three and C of degree two. At common t the bracket is t/9−t²/36, so the crossing occurs at reward 5. This shows that biasing the per-vertex choices is unnecessary. The eight-vertex example does not claim minimality for two crossings or a bound on how many crossings can occur.
