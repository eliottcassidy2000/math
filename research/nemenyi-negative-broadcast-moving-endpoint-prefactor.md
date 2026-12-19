# Negative broadcast: the moving endpoint determines the whole worst-history scale

The [periodic-control variational formula](https://github.com/eliottcassidy2000/math/blob/291182d5d61ce765b16213fa9c132e85cdbc03d0/research/shannon-negative-broadcast-worst-history-periodic-control.md) and the [constant-control optimum for the limiting interval](https://github.com/eliottcassidy2000/math/blob/2061e2070d0718b2681d3727198e345fee639bd3/research/hardy-broadcast-exact-worst-history-negative-correlation.md) give the worst-history exponential base. Keeping the **finite-depth** interval instead gives an exact scale up to constant factors, including prefactors from slow interval closure. It also identifies a concrete real leaf assignment achieving that scale.

Use a strictly positive homogeneous binary channel with 1−p−q<0, on the full d-ary tree, d≥2. Let φ be its decreasing log-likelihood update, with unique maximizing field x* for |φ′| and maximum ρ. The side-field interval at height h is E_h=(d−1)φ(I_(h−1)), with I₀=[−∞,+∞] and I_h=dφ(I_(h−1)) as ordered intervals. These ranges are nested and their endpoints are realized by actual unanimous side boundaries (the optimizing sign depends on parity). Let e*=x*−φ(x*).

Suppose e* is outside the limiting E∞. Translate the side intervals by −e*, and reflect signs if necessary so the limiting translated interval is positive; call the resulting intervals U_h. Set a_h=dist(0,U_h), and a=lim a_h>0. Write
```
ψ(y) = φ(x*)−φ(x*+y),
H(r)=r+ψ(r),
r_h=H^−1(a_h),   r=H^−1(a),
k(y)=log(ρ/|φ′(x*+y)|).
```
After the possible reflection, the same odd ψ describes the recursion y_(h+1)=u_(h+1)−ψ(y_h). In particular k is even. For each fixed channel and degree, the optimum next-leaf TV with an unlimited history satisfies
```
W_n = Θ( ∏_(h=1)^n |φ′(x*+r_h)| ).
```
The constants in Θ are uniform in n. In contrast, the exponential base alone replaces every r_h by r.

## The weighted telescoping inequality

Direct differentiation of the two-row odds formula shows that |φ′(x*+y)| has the form A/(B+C cosh y), with A,B,C positive constants. Consequently ψ is odd, increasing, ρ-Lipschitz, and concave on [0,∞); k is even and convex, and strictly increasing on [0,∞). In particular the nonnegative weights s_h=k′(r_h)/H′(r_h) increase and stay bounded because r_h increases to r. The function k ∘ H^−1 is convex on the nonnegative line: k increases and is convex, and H^−1 increases and is convex.

For arbitrary y the supporting-line bound on that function gives
```
k(y) ≥ k(r_h)+s_h(H(|y|)−a_h)
     ≥ k(r_h)+s_h(H(y)−a_h).
```
On the actual path H(y_i)=u_(i+1)+y_i−y_(i+1), where u_(i+1)≥a_(i+1) whenever s_(i+1)>0. If s_(i+1)=0 the inequality needs no bound on u. Therefore
```
Σ_(i=0)^(n−1) k(y_i)
 ≥ Σ_(h=1)^n k(r_h) + Σ_(i=0)^(n−1) s_(i+1)(y_i−y_(i+1))
 ≥ Σ_(h=1)^n k(r_h)−O(1).
```
The last correction is bounded by summation by parts, since states are uniformly bounded and the weights have bounded variation. The optional control at the root, used just to define y_n in this inequality, may be chosen arbitrarily in its available interval and does not affect conditioned root-to-leaf influence. This proves the upper comparison for every possible history.

For the lower bound, choose u_h=a_h at every sufficiently deep side group, using the actual nearer endpoint. For early h whose interval includes zero, use any feasible side field: there are only finitely many such h and the initial cost is bounded. The recursion for later h gives
```
|y_h−r_h| ≤ ρ|y_(h−1)−r_(h−1)| + ρ(r_h−r_(h−1)).
```
The second term telescopes in h and ρ<1, so Σ_h |y_h−r_h|<∞. Since k is Lipschitz on the bounded state range, summing losses differs from Σ k(r_h) by O(1) (shifting the index from 0,…,n−1 to 1,…,n telescopes one more bounded term). The endpoints from distinct side forests are simultaneous real histories. No unproved attainability of arbitrary interior values is needed for this lower bound.

## Slow interval closure is visible in the answer

If Σ_h(a−a_h)<∞ (in particular under geometric closure), the optimal scale is Θ(β^n) with β=|φ′(x*+r)|. If the interval approaches its endpoint with a_h=a−c/h+O(log(h)/h²), c>0, expansion of k ∘ H^−1 instead yields
```
W_n = Θ(β^n n^(c k′(r)/H′(r))).
```
This conditional formula separates the endpoint-approach problem from the optimization over all histories. It does not claim that a specified channel has this slow closure. In either case no periodic or aperiodic detour improves the scale beyond a constant factor. The [earlier interior-prefactor result](https://github.com/eliottcassidy2000/math/blob/ba29ba4f8d1dab38624ce58d0727b3d7d3e8b2ae/research/nemenyi-broadcast-optimal-tilt-side-criterion-and-prefactor.md) treats e* strictly inside the limiting interval, where a moving endpoint is not needed.

These are worst feasible histories, not typical histories or a sampling strategy. The structural distinction matches the [clock versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md) distinction in one limited sense: the asymptotic period/rate alone discards the finite-depth correction, which requires the marked endpoint data.
