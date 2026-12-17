# The optimal scalar Artin mesh: endpoint loss and the first gain from retuning

This refines the adaptive-grid observation in [the Artin finite-bin source audit](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md). It concerns the scalar envelope only. The source uses a single common grid and normalization; the calculation below does not change either in the original Artin argument.

Let f on [0,X] be positive, decreasing (nonincreasing is enough) and C^4. For R cells minimize the left-endpoint cost sum (x_(i+1)-x_i)^2 f(x_i). In the coordinate
```
s(x) = integral_0^x sqrt(f(t)) dt,   S=s(X),   h=S/R,
g(s) = dx/ds,   a(s)=(log g)'(s),   a_bar=(1/S) integral_0^S a,
```
the exact optimum to third order is
```
S h + h² log(g(S)/g(0))
    + h³ [ -(a(S)-a(0))/6 + (7/12) integral a²
            - integral (a-a_bar)² ] + O(h⁴).
```
In particular the second coefficient is forced by the endpoint ratio: in the original mesh it is `S² log(f(0)/f(X))/(2 R²)`. Equal sqrt(f)-mass already attains it. Optimizing the mesh beyond equidistribution first saves at order R^-3, exactly `S³ integral_0^S (a-a_bar)² / R³` relative to equal mass. It saves strictly at that order unless a is constant. One explicit mesh attaining the optimum to the displayed accuracy uses s-lengths
```
l_i = h - h² (a(i h) - (sum_j a(j h))/R),   i=0,...,R-1.
```
The last mean is the discrete one, so the lengths sum exactly to S.

## Proof

Write s_i for the left endpoint, l_i=s_(i+1)-s_i, and d_i=l_i-h. The cell cost in s-coordinates is `(integral_(s_i)^(s_i+l_i) g / g(s_i))²`. Taylor expansion gives
```
l_i² + a_i l_i³ + b_i l_i⁴ + O(l_i⁵),    b=a'/3+7a²/12.
```
Since g is nondecreasing, every cell costs at least l_i². A minimizer exists in the compact closed simplex allowing zero cells, and comparison with the equal mesh first gives E=sum d_i²=O(h²) and max l_i=O(h). The estimates below also show positivity for large R.

For this first class of meshes, at cubic accuracy use
```
sum a_i l_i³ = h² integral a + O(h³ + h^(3/2) sqrt(E) + h E).
```
Indeed, the left sum for `integral a` has error O(sum l_i²)=O(h), and `l_i³=h² l_i+2h² d_i+O(h d_i²)` with the uniform mesh bound. Comparing again with the equal mesh and absorbing the mixed term into E yields E=O(h³). Hence sum |d_i|=O(h).

For every mesh with this stronger bound,
```
sum a_i l_i = integral a − (h/2)(a(S)−a(0)) + O(h²),
sum b_i l_i⁴ = h³ integral b + O(h⁴).
```
For the first line, apply the cellwise first-order integral expansion; the sum of `a'_i l_i²` equals `h integral a' + O(h²)`, using max l_i=O(h) and sum |d_i|=O(h). The same two bounds give the second line by replacing `l_i⁴` with `h³ l_i`. The sum of O(l_i⁵) terms is O(h⁴). Substituting in the cost, its only remaining variable term beyond the equal-mesh expansion is
```
E + 2h² sum a_i d_i
  = sum (d_i+h²(a_i-m))² − h⁴ sum (a_i-m)² ,
m = (sum a_i)/R.
```
Every s_i differs from ih by O(h), so `h sum (a_i-m)² = integral (a-a_bar)² + O(h)`. This gives the lower bound. The explicit lengths stated above are positive for large R, have E=O(h³), and make every squared residual O(h^6) because the samples at s_i and ih differ by O(h). They attain the lower bound within O(h⁴).

As a calibration, take f(x)=exp(-2x). Then S=1-exp(-X), g(s)=1/(1-s), a(s)=1/(1-s), and `integral (a-a_bar)²=e^X-1-X²/(1-e^-X)`. For X>0 this saving coefficient is positive by strict Cauchy–Schwarz. For the Artin envelope f the same statements apply on any fixed finite interval with the source's positive parameters. They are asymptotics at fixed outer parameters, not bounds uniform in those parameters and not a new prime or shtuka claim.
