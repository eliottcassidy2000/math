# Sharp log-grid compression for the deadline channel

The [nested-channel capacity formula](https://github.com/eliottcassidy2000/math/blob/f48106ec5861f9bed4f9d021f913ac087872061c/research/gilbreath-deadline-channel-exact-capacity-and-jacobi-spectrum.md) and the [sparse-menu bound](https://github.com/eliottcassidy2000/math/blob/e73337bf26ef264e99e4cd217b6c895ae9abd841/research/gilbreath-deadline-capacity-sparse-menu.md) simplify in log-mass coordinates. The compression constant improves from 1/8 to **1/24**, asymptotically sharp when the available log span is not bounded. With freely selectable deadlines the optimal menu is a geometric progression; on a prescribed irregular grid the Monge inequality gives a faster exact search.

## The score is a strictly concave function of the log gap

For a positive edge [a,b], let t=log(b/a)>0. The exponentiated-capacity contribution is
```
g(t)=(1−exp(−t)) exp(−t/(exp(t)−1)).
```
An edge from 0 contributes exactly 1. Set x=t/2. Then (log g)'=x/(2 sinh²x)>0 (the derivative here is in t). The sign of g'' is the sign of
```
sinh²x − 2x sinh x cosh x + x².
```
This expression vanishes at zero and its derivative in x is −4x sinh²x. Hence g is increasing and strictly concave.

For a menu of k≥2 points one can always use both available endpoints: moving the first point to the left or the last to the right does not change the initial 1 and increases the adjacent gap score. If all masses between q₁ and qₘ may be chosen, Jensen now gives the exact optimum
```
C_k = log(1+(k−1)g(T/(k−1))),     T=log(qₘ/q₁).
```
Equality requires equally spaced log masses, i.e. a geometric progression. The dense limit is C_∞=log(1+T/e), and for fixed T>0 the loss is asymptotic to T³ / [24(e+T)(k−1)²].

On an irregular grid let u_i=log q_i. For a<a'<b<b', concavity gives
```
g(u_b'−u_a)−g(u_b−u_a) ≤ g(u_b'−u_a')−g(u_b−u_a').
```
Here u_b' denotes u_(b'), and similarly for a'. The same inequality holds when a is the initial zero-mass vertex, since its edge score is constant. Thus in each dynamic-programming layer the maximizing predecessor (take the greatest index on ties) is nondecreasing as the target advances. This follows by applying the inequality to two hypothetical reversed optimizers. Select the midpoint target, scan its allowed predecessor interval, and restrict the left and right halves according to that predecessor. At each recursion level the search intervals partition the predecessor range up to one endpoint per interval, giving O(m log m) comparisons per layer and O(km log m) total. This is in the same real-arithmetic model as the quadratic search; it does not make floating-point ties exact.

## The exact coarse-edge loss and its sharp constant

Splitting an edge of total log length t cannot give more than t/e, by Jensen's integral bound on the original mass variable. This supremum is approached by a fine mesh. The largest possible log loss on that edge is therefore the explicit function
```
L(t) = log((t/e)/g(t))
     = log(x/sinh x) + x coth x − 1,     x=t/2.
```
Its derivative in x is 1/x−x/sinh²x, nonnegative since sinh x≥x. Also 1/sinh²x ≥ 1/x²−1/3: equivalently (1−x²/3)sinh²x≤x², and the coefficients after x² are nonpositive in the power series on the left. Indeed the coefficient of x^(2j) in sinh²x is 2^(2j−1)/(2j)!, with ratio to its predecessor at most 1/3 for j≥2. Thus L(t)≤t²/24 for all t, and L(t)=t²/24+O(t⁴) at zero.

If the coarsened menu preserves the first mass, and only gaps of log length ≤δ contain any discarded mass, the entire capacity loss is at most L(δ)≤δ²/24. Unchanged edges incur zero loss. To see that 1/24 cannot be decreased uniformly over unrestricted log spans, take many equal log gaps δ and arbitrarily fine subdivisions as the original menu. The total loss approaches L(δ) as the number of gaps grows: the unchanged initial contribution 1 becomes negligible. Then let δ tend to zero.

These are statements about the synthetic nested deadline channel and its optimized prior. They establish neither a true prime-gap distribution nor any Gilbreath wall bound.
