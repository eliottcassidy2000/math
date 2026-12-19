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

## Normalized moments at and below the transition

Write S_n(q)=3^(nq) Z_n(q)=Σ x^q. For s>2 the [stabilized small-box multiplicities](https://github.com/eliottcassidy2000/math/blob/7eb14df1e73ffa2e1a23749168054b91e9e0eea9/research/rule90-distance-exact-small-box-multiplicities.md) give
`lim_n S_n(−s)=Σ_(k≥1) φ(k)/k^s=ζ(s−1)/ζ(s)`.
Each fixed numerator count is bounded above by φ(k) and eventually equals it. This justifies dominated convergence; the Dirichlet series identity follows from Σ_(d|k) φ(d)=k.

At the critical order the normalized sum does not converge: **S_n(−2)=Θ(n/log n)**. Here is a finite-renewal proof not requiring an independence assumption on successive run lengths. Use the probability measure on nested Stern intervals assigning weight 1/(xy) to the depth-n pair (x,y). Its two child probabilities are determined by the telescoping identity above. Label a switch whenever the next shear updates the smaller rather than the larger denominator; take a deterministic tie convention at the initial pair. After each switch the ratio is r∈[1,2]. If τ is the number of shear steps to the next switch, conditionally on the past P(τ>i)=r/(r+i) for i≥0. In particular the conditional mean of min(τ,n) is between H_n and 2H_n, where H_n=Σ_(i=1)^n 1/i.

Let N_n be the number of completed switches in n steps. The sum of these n-truncated interswitch intervals through switch N_n+1 lies between n and 2n, deterministically: the last interval overshoots the remaining time even after truncation. The event that interval j is included is determined before that interval is drawn. Thus summing the conditional mean bounds gives
`n/(2H_n) ≤ E(N_n+1) ≤ 2n/H_n`.
This argument only uses conditional tail bounds, not iid run lengths.

On the other hand the finite shear recursion gives
`S_(m+1)(−2)−S_m(−2) = Σ_(depth m) 1/(x+y)^2`.
At a state with interval weight 1/(xy), the next-switch probability is p=min(x,y)/(x+y)≤1/2. The increment's summand equals interval weight times p(1−p), between one-half and one times the switch probability contribution. Summing over m<n yields
`1+(1/2)E N_n ≤ S_n(−2) ≤ 1+E N_n`.
Combining the displays proves the critical order, for example
`1/2+n/(4H_n) ≤ S_n(−2) ≤ 2n/H_n`.
The result determines the polynomial-scale critical correction, though not its asymptotic constant.

## The exact critical constant: one half

The preceding switch proof can in fact be sharpened to

    S_n(−2) = n/(2 ln n) · (1+O(ln ln n/ln n)).

The Markov state x=r−1 immediately after a switch lies in [0,1]. If the next run has shear count k≥1, including its terminating switch, the next state is 1/(k+x) with probability
`(1+x)/[(k+x)(k+1+x)]`.
The invariant law of this transition is dx/((1+x) ln 2). Indeed substitution z=1/(k+x) in its integral against the transition turns the k-th term into the integral on [1/(k+1),1/k] of f(z)/((1+z) ln 2), and these intervals partition (0,1].

**Uniform averaging at the random stop.** The run-count CDF at x is k/(k+1+x), decreasing in x. A common uniform variable couples k monotonically nondecreasing with x, hence the next state monotonically *decreasing*. Its mean is
`m(x)=(1+x)Σ_(k≥1) (k+x)^−2−1`.
The coupling bounds the Lipschitz norm of Lf by Lip(f) sup|m'|, for L the transition. This constant is strictly below one: by monotonicity m'≤0, and
`−m'(x)=Σ_(k≥1)(2+x−k)/(k+x)^3≤(1+x)^−2+x/(2+x)^3−1/125≤124/125`,
using the negative k=4 summand and discarding the other nonpositive summands. Thus for any Lipschitz f, the Poisson solution h=Σ_(j≥0)L^j(f−πf) converges uniformly. If M=N_n+1, summing h−Lh until M yields
`E Σ_(j=1)^M f(x_(j−1)) = (πf) E M + O_f(1)`.
This follows by bounded stopping: the event M≥j is known before sampling transition j, so the conditional differences telescope in expectation. It is not an assumption of iid runs.

**The switching frequency.** The conditional mean of min(τ,n) is (1+x) ln n+O(1), uniformly in x; the stationary mean of 1+x is 1/ln 2. The overshoot of the stopped truncated sum above n is at most min(n,max_(j≤M) τ_j). For t≥1 the tail of this maximum is ≤min(1,2 E M/(t+1)) up to integer rounding, by summing the conditional run tails at the included checkpoints. Since the previous estimate already gives E M=Θ(n/ln n), integrating this tail bounds the overshoot by O(n ln ln n/ln n). Applying the stopped averaging identity to 1+x then gives
`E M = (ln 2)n/ln n · (1+O(ln ln n/ln n))`.

**The reward per switch.** The exact increment in S_n(−2) is the expectation of p(1−p) at a physical step, with p the next-switch probability. A full run starting at ratio r contributes expected reward
`R(r)=r Σ_(a≥0)(r+a+1)^−2`,
by multiplying the survival probability r/(r+a) by p(1−p). Its invariant mean is
`(1/ln 2) ∫_1^2 Σ_(a≥0)(r+a+1)^−2 dr = 1/(2 ln 2)`.
The last, incomplete run's future expected reward is at most one (it is bounded by the remaining cumulative switch hazard). Apply stopped averaging to the Lipschitz function R(1+x); this proves the stated critical constant and error term.

Archive connections: [conditional time fibers](https://github.com/eliottcassidy2000/math/blob/ff50fec808d638ac7dcb76db4d0db9457c9ac362/research/rule90-stern-strip-exact-conditional-fibers-and-dimension-spectrum.md) explain why pressure of the spatial projection is a different measurement from typical fiber dimension; [the exact switch costs in the Rule 30 strip](https://github.com/eliottcassidy2000/math/blob/989f19f73520fc9f2b771c42437d66678943439e/research/rule30-width21-optimal-excursion-cost-and-aperiodic-extremizer.md) motivate grouping by first exits rather than by isolated bit choices; [the joint anisotropic collision law](https://github.com/eliottcassidy2000/math/blob/0f1a05f3a8291516d2b32a83a21a44059cea8c85/research/rule90-strip-joint-anisotropic-collision-factorization.md) gives another case where a shared prefix and its unbalanced tail carry different costs. The result does not address the stationary Rule 30 or infinite Gilbreath conjectures.
