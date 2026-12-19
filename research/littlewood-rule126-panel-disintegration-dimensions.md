# Exact-dimensional fibers in the Rule 126 joint live-cell law

In the [Rule 126 panel law](https://github.com/eliottcassidy2000/math/blob/6a7178df851dde9cfe1102a85e9a227a5e03ef0b/research/littlewood-rule126-dyadic-live-measure-stern-pascal-duality.md), the limiting scaled backward time offset D and spatial position X have representation
```
D = Σ d_j 2^(-j),   Y = Σ y_j 2^(-j),   X = min(Y,2−Y),
(d_j,y_j) are independent uniform draws from {(0,0),(1,1),(0,2)}.
```
The exact dimensions split as follows:
```
joint (D,X):                        log₂ 3
backward-time marginal D:           h₂(1/3) = log₂ 3 − 2/3
conditional spatial law X | D:     2/3 for almost every D.
```
Here exact dimension means the almost-sure small-ball scaling exponent, and h₂ is binary entropy. This complements the [spatial marginal](https://github.com/eliottcassidy2000/math/blob/c1e3a6a495d2f3f01b93020205f0a9715d39ae64/research/rule126-stern-spatial-collision-dimension-singular-measure.md) rather than identifying the conditional law with it.

**Conditional law.** Given the time digits d_j, every y_j with d_j=1 is fixed to 1; at the other positions it is independently 0 or 2 with equal probability. Thus Y=D+2Z where Z has free fair binary bits exactly at the zero positions of D and zeros elsewhere. At level n every occupied dyadic cylinder of Z has mass 2^(−z_n), with z_n the number of free positions by n. A ball of radius 2^(−n) contains the containing dyadic interval and meets at most a bounded number of adjacent intervals of the same length; this gives the exact dimension when z_n/n converges. The frequency is 2/3 almost surely by the strong law. Reflecting all free bits sends Y to 2−Y without changing its conditional law. The fold X therefore preserves exact dimension: away from the crease a ball pulls back to two mirror balls of equal mass, and the crease has zero conditional mass almost surely because infinitely many free bits remain.

**Time marginal.** D is binary Bernoulli with parameter 1/3. Its dyadic-cylinder exponent follows from the strong law. The same small-ball exponent is the binary entropy: the terminal runs of equal digits have sublinear length almost surely (geometric tail and Borel–Cantelli), so neighboring dyadic cylinders can differ in their digit counts by at most o(n) at a typical point.

**Joint law.** Before folding, the three maps of ratio 1/2 place copies at the three corners of the triangle with vertices (0,0),(1,1),(0,2). They have disjoint interiors. A level-n triangle has mass 3^(−n), and a ball on that scale meets a bounded number of disjoint interior triangles of that area (all intersecting triangles lie in a constant-factor enlargement of the ball). A slightly smaller level triangle containing the sampled point fits inside the ball. This yields dimension log₂ 3. Reflecting y_j by swapping 0 and 2 leaves d_j unchanged, hence reflects the joint law across Y=1; folding doubles ball mass away from the crease and preserves the same exponent. The crease has measure zero by the conditional description.

These are geometric properties of a fixed public Rule 126 control. They make no assertion about the Rule 30 center or the distribution of actual prime differences.
