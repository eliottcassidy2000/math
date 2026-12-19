# The Rule 90 distance marginal freezes exactly at moment order −2

For the half-strip distance measure μ, let Z_n(q) be the sum of μ(I)^q over level-n dyadic boxes. The [integer collision transfers](https://github.com/eliottcassidy2000/math/blob/c1bc2f24e8fa3e6e1f368f199aaa89b0cec396ea/research/rule90-distance-all-integer-collision-moments-and-fibonacci-max.md) concern q≥2. For **all real q** the logarithmic pressure exists. In particular
```
log₂ Z_n(q) = −q n log₂ 3 + n P(q) + o(n),
P(q)=0 for q≤−2,   P(q)>0 for q>−2.
```
Thus for q≤−2 the generalized dimension is exactly `q log₂(3)/(q−1)`, and outside that range the pressure is strictly above the affine frozen branch. The endpoint local dimensions are also attained: log₂3 at 0 and log₂(3/φ) at 2/3. This “freezing” concerns the box-moment rate of the projected live-cell measure.

## Stern pairs and existence of the pressure

As in the [distance carry law](https://github.com/eliottcassidy2000/math/blob/46226a408ab132562daf423b2e3b54708b2c7a4b/research/rule90-strip-distance-marginal-carry-collision.md), the integer box masses 3^n μ(I) are the first coordinates x of the length-n words of shears acting on (1,1). The two descendant pairs are (x,x+y) and (x+y,y), with reflection exchanging x and y. At depth n their coordinate ratio is at most n+1. Consequently `Σ x^q` has the same exponential rate as the sum over words of the q-th power of the largest coordinate. That largest coordinate is the induced column-sum norm of the product of the two shear matrices. Submultiplicativity gives submultiplicative word sums for q≥0 and supermultiplicative sums for q≤0. Fekete's lemma proves existence of the pressure in either case; the polynomial ratio error does not change it.

The exact interval weight obeys
`1/[x(x+y)] + 1/[(x+y)y] = 1/(xy)`.
Thus the sum of 1/(xy) at every level is one. Since x/y lies between 1/(n+1) and n+1, the sum of x^(−2) lies between 1 and n+1 (the all-same choice with x=1 gives the lower bound). For q≤−2 the sum of x^q is similarly between 1 and n+1. This proves the frozen rate.

## Why every q above −2 has positive pressure

It suffices to consider q=−2t with 0<t<1, since nonnegative moments of the integer box masses already sum to at least 2^n. Group the shear instructions into **first-switch blocks**. At a checkpoint the smaller denominator is x and the larger is rx with 1≤r≤2, and the designated continuing shear would increase the larger. Follow this shear a times then switch, with a≥0. A switch makes a new balanced checkpoint, and its relative interval weight is
```
w_a(r)=r/[(r+a)(r+a+1)].
```
The weights telescope to one, uniformly in the ratio. Local weight w₀ is between 1/3 and 1/2, so w₀^t−w₀ has a positive uniform lower bound δ. The tail weight for a>A is at most 2/(A+2); take A large enough to make it less than δ/2. We then have **Σ_(a≤A) w_a(r)^t ≥ 1+δ/2** for every admissible checkpoint.

Concatenate j such blocks. They form a prefix-free family for each fixed j (the switch ends a block), and the summed product weights (xy)^(−t) grow by at least (1+δ/2)^j. For a requested depth n take j=floor(n/(A+1)); no block uses more than A+1 instructions. Pad each leaf to depth n by repeating its current shear. The words remain distinct, and only the larger denominator grows, by at most a factor n+1, so padding costs only a polynomial factor. Finally reflection and the arithmetic–geometric mean give `Σ x^(−2t) = (1/2)Σ(x^(−2t)+y^(−2t)) ≥ Σ(xy)^(−t)`. This proves positive exponential growth, strictly above the branch at −2.

The lightest box has mass 3^(−n) at the all-zero address. Together with the [Fibonacci maximum](https://github.com/eliottcassidy2000/math/blob/c1bc2f24e8fa3e6e1f368f199aaa89b0cec396ea/research/rule90-distance-all-integer-collision-moments-and-fibonacci-max.md) this bounds every local exponent between log₂(3/φ) and log₂3; the extremal addresses give equality by comparing balls with dyadic boxes.

Archive connections: [conditional time fibers](https://github.com/eliottcassidy2000/math/blob/ff50fec808d638ac7dcb76db4d0db9457c9ac362/research/rule90-stern-strip-exact-conditional-fibers-and-dimension-spectrum.md) explain why pressure of the spatial projection is a different measurement from typical fiber dimension; [the exact switch costs in the Rule 30 strip](https://github.com/eliottcassidy2000/math/blob/989f19f73520fc9f2b771c42437d66678943439e/research/rule30-width21-optimal-excursion-cost-and-aperiodic-extremizer.md) motivate grouping by first exits rather than by isolated bit choices; [the joint anisotropic collision law](https://github.com/eliottcassidy2000/math/blob/0f1a05f3a8291516d2b32a83a21a44059cea8c85/research/rule90-strip-joint-anisotropic-collision-factorization.md) gives another case where a shared prefix and its unbalanced tail carry different costs. The result does not address the stationary Rule 30 or infinite Gilbreath conjectures.
