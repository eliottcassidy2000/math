# The exact optimum of the joint modular cut relaxation

The [joint Flanders–affine-unit test](https://github.com/eliottcassidy2000/math/blob/ed7b3379afab926a24ee341d562c72bdce01e876/research/erdos-elliptic-modular-wire-rank-space-uniform-gap.md) used interval boxes to prove a lower bound on the limiting wire surcharge. Its three-cut optimization has a unique exact minimizer. The optimum of this necessary-condition system—not necessarily of actual wire cost—is G=3.1561760008… in squared normalized total wire dimension, giving a limiting surcharge lower bound (1/2)log₂G = **0.82908882898… bits** for both nine-point groups in characteristic three.

Take sorted limits 1≤x≤y≤z and g=xyz. Keep only three of the six necessary constraints in the cited note:
```
2yz(x−1) ≥ x,   z(x+y−2) ≥ x,   x(y+z−2) ≥ y.
```
Define Y(t)=(2−t)/(3−2t) and F(t,y)=y(2t−(t−1)y). Let t be the unique number in (1.24591,1.24592) solving
```
t²/[2(t−1)] = F(t,Y(t)).
```
Existence follows by substituting the rational endpoints: left minus right is positive at the lower endpoint and negative at the upper one. The left side is strictly decreasing there, while the right side strictly increases, since Y increases and F increases in each variable in the given ranges. Put G=t²/[2(t−1)] and Z=G/[tY(t)].

Suppose g≤G. Sorting implies x≤G^(1/3)<1.47 and y≤√G<2. The first constraint says g≥x²/[2(x−1)] and x>1. This bound decreases on (1,2), so x≥t. The second says (g−x²)y≥g(2−x), whence
```
y ≥ G(2−x)/(G−x²) ≥ G(2−t)/(G−t²)=Y(t).
```
Here g−x²>0, and g(2−x)/(g−x²) decreases in g. The derivative of G(2−x)/(G−x²) in x has the sign of 4x−x²−G, which is positive on [t,1.47]. Finally the third constraint gives g≥F(x,y). On t≤x<1.47 and Y(t)≤y<2 the two partial derivatives of F are positive, so g≥F(t,Y(t))=G. Equality forces x=t,y=Y(t),z=Z.

This triple satisfies all six constraints: the three used above are equalities, and the other three are strict. For a rational check of the latter, the defining root bracket gives 1.245<x<1.247, 1.48<y<1.49 and 1.70<z<1.72. Plugging the lower endpoints into positive factors and upper endpoints into the subtracted x, y, or z shows respectively y(x+z−2)>x, 2xz(y−1)>y and 2xy(z−1)>z. The same intervals certify the order of the coordinates. Thus the optimum is exact without a box search. This is an additive limit lower bound, not an assertion that any protocol attains the feasible ratio triple.
