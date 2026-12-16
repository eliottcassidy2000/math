# Two-sided bounds for the random-profile Lyapunov exponent

For the [stationary exponent χ](https://github.com/eliottcassidy2000/math/blob/fbb437467768284241e9e3e70abba21d84eb733a/research/gilbreath-random-profile-stationary-lyapunov-exponent.md), one extra bit of past direction gives both a lower bound and a stronger upper bound:
```
                 −0.831 < χ < −0.785.
```
The corresponding convergent series evaluate to about −0.830355 and −0.785246. This concerns uniformly sampled full direction words, not prime gaps.

Write A f(x)=∫₀ˣf, D f(x)=∫_(1−x)^1 f, and L(z)=½log(z(1−z)). Normalizations of intermediate shapes cancel in a gain. For any normalized increasing shape, let z=∫ A f. Then z≤1/2, ∫ D f=1−z and the fair conditional log gain is L(z), increasing in z up to 1/2.

## Three extremal shapes after a reset

Write g≼h if h/g is nondecreasing, disregarding common normalization. This order puts the normalized h distribution farther to the right, hence decreases the mean of 1−x, the A gain. The operator A preserves the order: A h/A g is a running weighted average of h/g. The kernel K(x,t)=min(x,t) of D² also preserves it: for x₂>x₁ the ratio K(x₂,t)/K(x₁,t) is nondecreasing in t, so the later weighted average of h/g cannot be smaller. This can also be seen by integrating the product of the two differences over pairs of t values.

After the most recent D, its output is nondecreasing and concave and starts at zero. Thus it lies between the shapes 1 and x in the order ≼: the ratio of the output to x is nonincreasing by concavity. If this D was preceded by another D, the ordered lower shape can be improved from 1 to D²1=x−x²/2, since the input to those two steps was nondecreasing and the min kernel preserves the order.

Suppose there are r consecutive A steps after the most recent D. Applying A^r to the comparison shapes gives the following bounds on the A gain:
```
 1/(r+3) ≤ z ≤ 1/(r+2),
 z ≤ (r+3)/((r+2)(r+4)) if the last D was preceded by D.
```
The gain for each shape is the ratio of the integrals after r+1 and r powers of A. In particular the third expression is the exact ratio for x−x²/2, not an interpolation of the first two bounds.

The fair stationary age r has weight 2^(-r−1), and the preceding extra bit is fair independently. Therefore
```
 Σ 2^(-r−1)L(1/(r+3)) ≤ χ
 χ ≤ Σ 2^(-r−2)[L(1/(r+2))+L((r+3)/((r+2)(r+4)))].
```
This keeps the full past shape implicit but prices one additional direction explicitly.

For a reproducible enclosure truncate at r=19. For all three arguments z in the r-th term, z≥1/(r+3) and z≤1/2, hence |L(z)|≤½log(2(r+3))≤r+3. The discarded absolute tail is at most (20+4)·2^(-20). To enclose each logarithm, first write its positive rational argument as 2^k times y in [1,2], then use log y=2Σ_(j≥0)((y−1)/(y+1))^(2j+1)/(2j+1), and use the same series for log 2. At 16 terms the omitted absolute tail for any y in [1,2] is <3^(-32); multiplying by |k| for log 2 still leaves room in both stated decimal bounds. The same positive-kernel comparison works with longer past words by using their action on the reset extremal shapes.
