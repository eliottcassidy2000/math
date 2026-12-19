# Exact finite optimality in the multiplication-graph list family

The [large-list construction](./cubic-three-torsion-large-list-radius-quadratic-graph.md) gives an asymptotically sharp unrestricted bound. At finite q=3^d there is an **exact** sharp bound among graphs of arbitrary functions F_3^(2d)→F_3^d. The same calculation gives a quantitative inverse statement for arbitrary lists. This is an ideal marked comparison result, not a claim about the distribution or computation of arithmetic classes.

## Quadratic spectral defect gives a radius penalty

Let A be a list of L distinct points in a finite F_3 affine space, and write S(l)=sum_(a in A) ζ^l(a) for a uniform dual functional, where ζ is a primitive cube root. Translation of the affine origin merely rotates S by a cube root. Let n_max(l) be its largest symbol occupancy and M(l)=n_max(l)−L/3. Since rotating the most frequent symbol to the real ray makes its real part (3/2)M(l), the nearest of the three points sqrt(L) ζ^j has squared distance
```
D(l) = |S(l)|² + L − 3 sqrt(L) M(l).
```
Parseval gives E|S|²=L. Any common-ball radius is bounded below by the mean plurality disagreement, hence
```
R(A) >= 2/3 − 2/(3 sqrt(L)) + E D/(3 L^(3/2)).
```
In particular coming within ε/sqrt(L) of the leading bound forces average squared distance of the normalized spectrum S/sqrt(L) from the three positive cube-root phases to be at most 3ε. No smoothness or maximum-coefficient assumption is needed. This quantitative inverse is stronger than saying that the list has roughly the correct pair-count second moment (all lists have that same second moment).

## Graph case: forced spectral planes and exact finite optimum

Write A={(x,g(x)):x in F_3^(2d)} for an arbitrary g with values in F_3^d, so L=q². Work in that ambient dual even if the graph lies in a smaller affine space (the restricted functionals are still uniform). For c=0 on the output coordinates, S(u,0) is q² at u=0 and zero elsewhere. On each nonzero c plane, Parseval in the input coordinates gives
```
E_u |S(u,c)|² = q² .
```
Thus the largest mean symbol weight on every such plane is at most (q²+2q)/3. Equivalently apply the preceding defect identity there, where its mean square is again L. The c=0 plane is fixed for the whole graph family; averaging it and the other planes gives the exact lower bound
```
R(A) >= 2/3 − 2/(3q) + 2/(3q²) − 2/(3q³).
```
The multiplication graph attains it by the positive-phase character sums and transitive center allocation in the earlier note. Hence an arbitrary graph with the same input and output dimensions cannot improve its finite radius. Equality in this graph radius bound necessarily makes every coefficient in every nonzero c plane one of q,qζ,qζ². This last condition characterizes saturation of the **mean plurality** bound; by itself it need not balance individual source-word agreements, so it is not asserted sufficient for radius equality without a center-allocation argument.

Moreover in the graph family the exact excess in the mean plurality disagreement over the displayed optimum is
```
(1−1/q) E_(u,c≠0) D(u,c)/(3q³).
```
The actual radius may be larger still if the plurality agreements cannot be distributed evenly. Thus the nonzero spectral planes and the center-allocation issue are separate finite tests.
