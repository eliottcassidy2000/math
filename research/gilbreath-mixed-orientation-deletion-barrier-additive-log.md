# Exact deletion-proof mixed-orientation cutoff: d+2 labels

The [deletion-proof Gilbreath catalogue barrier](https://github.com/eliottcassidy2000/math/blob/d538ec6bb2fa55d37bed1590c919a15653df53e3/research/gilbreath-subsequence-template-diameter-and-mixed-orientation-barrier.md) forces a constant comparison word by d ceil(log₂ d)+d−1 labels. The **additive** bound d+ceil(log₂ d) suffices. More precisely, if the first direction change occurs at signed difference order r (3≤r≤d), the catalogue has fewer than d+ceil(log₂ r) labels. The second argument below sharpens this further to the exact threshold **d+2** for every d≥3. At depth three the witness (0,1,4,8) works on four labels.

Use the same model: for every ordered subset of d+1 labels, every comparison in a given row has one specified strict direction, independent of the subset. Reverse and negate the catalogue if the second-order direction is downward. Now all difference orders <r are signed positive on every selected subset and the r-th signed difference is negative.

Set i=r−1, L=ceil(log₂ r), j=i+L. If K≥d+L then j≤K−1−(d−r). The triple (x_(r−2),x_h,x_(h+1)) for each h=i through j−1 can be read as *consecutive* selected entries: select all r−2 labels before x_(r−2), then append d−r labels after x_(h+1). This is d+1 labels total. Its positive second-order difference gives
```
x_(h+1)−x_(r−2) > 2(x_h−x_(r−2)).
```
After L steps, x_j−x_(r−2)>r(x_i−x_(r−2)).

Now select x_0,...,x_(r−2),x_i,x_j, and append d−r labels. The signed order-r difference on the displayed entries is x_j−r x_i+C for a constant C from the first r−1 labels. The key is the sharper inequality **C≥(r−1)x_(r−2)**, not a crude absolute-value bound. To see it, put n_t=Δ^t x_0 on the first r consecutive labels. All n_t for 1≤t≤r−1 are positive; n_0=x_0 can have either sign. Newton's formula gives C=r x_(r−1)−P(r), with P(m)=Σ_(t=0)^(r−1) binom(m,t)n_t the interpolation through the first r labels. The n_(r−1) coefficient in C cancels. For t≤r−2 the coefficient is
```
r binom(r−1,t)−binom(r,t)
  = (r−1) binom(r−2,t) · r/(r−t).
```
The t=0 coefficient is exactly r−1, and every other multiplier r/(r−t) is at least one. Comparing with Newton's formula for x_(r−2) proves the inequality. Hence the selected order-r difference is positive, a contradiction.

This does not rule out mixed orientations on actual consecutive primes. It shows they cannot be enforced merely by keeping an arbitrary d+1 subset of a sufficiently long shift list. The smaller threshold comes from reserving the very same early labels for the triple and higher-difference tests, and measuring the exponential growth from the last of those early labels. Compare the [shift catalogue from the consecutive-prime theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/85bec79a0221d7a231222b4311c9dca9428976f5/concepts/guarded-computation/gilbreath-consecutive-prime-triangles-sharp-power-base.md), and the [sparse wheel endpoint accounting](https://github.com/eliottcassidy2000/math/blob/9e7a3e37dc0f47b7c70b66d6ad8f5e146f1dae6e/research/gilbreath-pascal-wheel-one-mark-exact-quadratic-construction.md), where endpoint rather than cell counts also sharpen the bound.

## Sharp improvement: two overlapping order-(r−1) reads suffice

Assume K≥d+2 and again let r be the first order at which the prescribed comparisons turn negative, after reflection if needed. Reserve d−r points after x_(r+1). Consider the first r points x_0,...,x_(r−1), and let P be their degree-(r−1) interpolation at indices 0,...,r−1. Put i=r−1, n=Δ^(r−1)x_0>0. Let Q be the degree-(r−2) interpolation of x_1,...,x_i, but indexed from 0 at x_1; put A=Q(r−1), its next extrapolated point. The consecutive-difference identities give
```
P(r)=A+n,
A−x_i = sum_(t=1)^(r−2) binom(r−2,t−1) Δ^t x_1 ≥ n.
```
For the inequality, Δ^(r−2)x_1=Δ^(r−2)x_0+n and every displayed difference from x_1 is positive. The binomial multiplier of this last term is r−2≥1. The first identity follows because the (r−1)-st difference of P at index 1 is the same n as at index 0.

Now read the order-(r−1) differences of the two r-tuples
```
(x_1,...,x_(r−2),x_i,x_r)
(x_1,...,x_(r−2),x_r,x_(r+1)).
```
Each occurs consecutively in an allowed d+1 selection by inserting x_0 *before* it and the d−r reserved points *after* it. Both must be positive. The first yields x_r>A. The second differs from the first in only its final two entries, so
```
x_(r+1) > A+(r−1)(x_r−x_i)
         > A+(r−1)(A−x_i) ≥ A+n=P(r).
```
Selecting (x_0,...,x_i,x_(r+1)) and the reserved points now makes its initial order-r difference positive: the last term exceeds the extrapolation from its initial r points. This contradicts the first direction change. The argument uses only d+2 points, independent of r.

Sharpness for every d≥3: on d+1 labels take x_j=2^(j+1)−2 for j<d and replace the last x_d by x_d−3. In Newton coordinates the original n_0=0 and n_t=2 for t≥1; modifying just the last point preserves n_0,...,n_(d−1) and makes n_d=−1. Every lower-order forward difference remains positive: those not touching the last point are unchanged, and for order 1≤t≤d−1 with right endpoint d the original difference is 2^(d−t+1)≥4, so subtracting 3 preserves its sign. The labels remain strictly increasing, and the top order is negative. There is only one selected subset at d+1, so this is an exact cutoff for the stated universal-subset model.
