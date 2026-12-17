# The twin deficit from a single far-edge rectangle of parallel quadruples

The [global parallel-quadruple reduction](https://github.com/eliottcassidy2000/math/blob/18b975f1572787ac7538ddfabfc41dc9b765d951/research/hardy-littlewood-triangle-deficit-from-almost-all-parallel-quadruples.md) sums all separations. It is enough to control an arbitrarily narrow fixed-width *fractional* band of the largest separations, plus two disjoint start ranges. The missing arithmetic estimate is isolated below. The replacement for taking a square root of a global second moment is a signed delay cancellation.

Write A(X) for the number of twin starts up to X and s₂=2C₂. Given any fixed η>0, choose β in (0,1) close enough to 1 that 1−β<η/2; choose an integer k≥2 so that α=β^k<η/2. Count only ordered pairs of twin starts p,q with
```
0 < p ≤ αX,    βX < q ≤ X.
```
Every separation h=q−p is greater than (1−η)X. The following single asymptotic is **equivalent** to the twin-prime main term and hence the Hardy–Littlewood triangle-deficit target:
```
A(αX)[A(X)−A(βX)] ~ s₂² α(1−β) X²/log⁴X.           (1)
```
One sufficient arithmetic form: for all but o(X) admissible h in the far band, count the four primes p,p+2,p+h,p+h+2 on the interval above with the singular series S(h) times the allowed length, divided by log⁴X, with uniform absolute error o(X/log⁴X). Equivalently one can seek cancellation already summed over this fixed rectangle. No estimate is needed on any h≤(1−η)X. In the full pair-count main term the supplied rectangle is a fraction 2α(1−β), which can be as small as desired.

## Local prime-factor prediction and discarded shifts

For fixed h the allowed p interval has length W_X(h)=[min(αX,X−h)−max(0,βX−h)]_+. Apart from rounding it is piecewise linear, bounded by X, and has total variation O(X). Its integral in h is α(1−β)X² by the change from (p,q) to (p,h). For S(h) use the pointwise Selberg upper bound, bounded fixed moments and average s₂² proved or sourced in the pinned global reduction. Its prefix mean and summation by parts give
```
∑_h S(h)W_X(h) = s₂² α(1−β) X² + o(X²).
```
Indeed the maximal prefix error up to X is o(X), and the weight has variation O(X). Outside admissibility the starts contribute at most O(X) (one prime forced to be 2 or 3); the near-diagonal overlap h=2 is outside the band for large X if 0<η<1, which suffices. A discarded set of o(X) h has o(X²/log⁴X) total actual and predicted contribution by the uniform upper sieve bound and Cauchy–Schwarz with the bounded second moment of S. This proves (1) from the stated open estimate.

## Why one cross rectangle determines the first moment

Set a(X)=A(X)log²X/(s₂X). The ordinary upper-bound sieve gives a(X)≪1. From (1), positivity and the upper bound on a(αX) give a(X)≫1 uniformly for all sufficiently large X. Dividing (1) by the normalizations of its two factors gives
```
a(X)=β a(βX)+(1−β)/a(β^k X)+o(1).
```
Fixed log shifts change the logarithms by relative O(1/log X), harmless on the compact range. Write u(X)=log a(X). For the two inputs x=u(βX) and y=−u(β^kX), the map log(βe^x+(1−β)e^y) has the form wx+(1−w)y, by integrating its derivatives along the segment from (0,0) to (x,y). On the bounded range of u one has δ≤w≤1−δ for some fixed δ>0. Thus
```
u(X)=w_X u(βX)−(1−w_X)u(β^kX)+e_X,     e_X=o(1).
```
Unroll only the first term k−1 more times. At the **same** address β^kX the positive coefficient is a product of k weights and the negative coefficient is 1−w_X. Before cancellation the sum of absolute coefficients is one, by ordinary telescoping. After cancellation it is at most 1−2δ^k, since the two contributions each have magnitude at least δ^k. All surviving addresses lie among β^j X with k≤j≤2k−1; the error is bounded by k times the largest |e| on the unrolled stages. Taking limsup of the bounded absolute log discrepancy forces zero. This also gives quantitative block contraction for controlled rectangle errors. Necessity of (1) is direct from the twin main term.

## Negative control: two arbitrary delays can retain an alternating mode

Take β=θ² and α=θ³ for 0<θ<1, without requiring α=β^k. Put a(exp t)=exp(d cos(πt/|log θ|)), with d small. Then a(βX)=a(X), while a(αX)=1/a(X). Hence a(X)=βa(βX)+(1−β)/a(αX) exactly, with a nonconstant periodic log profile. The cumulative synthetic model A(X)=s₂X a(X)/log²X is increasing eventually for sufficiently small d, with derivative less than one. Floor at integer X and hold constant between integers. The model satisfies (1) asymptotically, but does not have the predicted cumulative main term. Thus the signed shared endpoint, not merely separation of the two mark ranges, makes the positive result work.

The known arithmetic of local factors and upper bounds only discards bad separations; it does not prove the far-edge prime quadruple estimate.

[Exact coefficient replay](checks/twin-far-edge-locked-delay-contraction.js): all 29,520 discrete weight schedules checked. The unrolling proof above handles arbitrary real weights in the stated range.
