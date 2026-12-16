# A deterministic Lyapunov exponent for random full-profile height

The [explicit strict mean–typical gap](https://github.com/eliottcassidy2000/math/blob/3a0de0cafb280d8d180c0820916c28482c1c385b/research/gilbreath-random-profile-strict-quenched-mean-gap.md) bounded the limsup. In fact, in the fair-direction model of [Shannon's factorial span theorem](https://github.com/eliottcassidy2000/math/blob/1e92cc370d8476fd80523460c793f08d90fb864b/research/gilbreath-random-strict-profile-factorial-mean-and-typical-span.md), there is a deterministic finite constant χ with
`
                  log S_d = log(d!) + χd + o(d)    almost surely.
`
It has an exact stationary-shape description below and χ≤−0.7617508843…. This is about random comparison words, not prime gaps.

## The continuous comparison operator

Let f≥0 be nondecreasing on [0,1], of integral one. Define A f(x)=∫₀ˣ f and D f(x)=∫_(1−x)^1 f. Normalize the output by its integral after each step. Both maps preserve nondecreasing shapes. For a two-sided fair stream of choices, iterate from a bounded positive shape in the distant past. The resulting normalized shape at time 0 converges to a unique f_*, independent of the starting shape. If ξ is the next choice, independent of the past, then
`
                           χ = E log ∫ ξ f_* .
`
In particular this formula uses a stationary infinite sequence of *whole shapes*, not the prior span alone.

## A two-descending reset with elementary contraction

The kernel of D² is min(x,t). For normalized nondecreasing f, ∫ t f(t)dt≥1/2, so x/2≤D² f(x)≤x. After one shared DD block, outputs from any two normalized inputs are therefore comparable with ratio in [1/2,2] before output normalization. Continue temporarily without normalizing; any common positive operator keeps a ratio between its previous bounds.

Every subsequent DD block halves the oscillation of this ratio. Indeed the ratio D²f(x)/D²g(x) is an average of f/g with weights proportional to min(x,t)g(t). All x>0 share the submeasure t g(t)dt/∫g, of mass at least 1/2, because min(x,t)≥xt and D²g(x)≤x∫g. Removing this common part bounds the oscillation by half the previous one. Renormalizing does not invalidate the relative estimate: if the unnormalized ratio lies in [a,a+δ] with a≥1/2, every normalized ratio is within 1+O(δ) of one. Fair streams contain arbitrarily many disjoint DD blocks in the past. Comparing any two sufficiently far past starting times on their common window thus proves the Cauchy property of normalized shapes and convergence in L1. It gives multiplicative agreement as well, so all sufficiently long past constructions give the same future gain. The limit is measurable, stationary under shift, and ergodic as a factor of the independent stream.

The stationary log gain is integrable. After a D step the normalized output is ≥x, because the mass in the largest x portion is at least x and the normalization denominator is at most one. If it is followed by r ascending steps before a read, the next gain is bounded below by the product bound for r+1 all-ascending steps applied to x, namely 1/(r+3)! (the integral of A^(r+1)x). This follows since every intermediate integral is ≤1, and if the last read is D it is no smaller than A on a nondecreasing shape. The age r has geometric tails. Thus the absolute log gain is integrable, and the ergodic theorem applies to its time average.

## The discrete rows have the same time-average gain

Represent the sorted length-m row as the step density f_m(x)=m x_i/S_m on its equal bins. With a selected integration, the rescaled unnormalized output density before its mass normalization takes the values 1/S_m+(A f_m)(i/m), or 1/S_m+(D f_m)(i/m), on the m+1 successive bins. Its integral is exactly S_(m+1)/((m+1)S_m). The L1 difference from the corresponding integral operator is O(1/m): its evaluation points are within 1/m of the output bin coordinates; the integrated profile is monotone with total variation at most one; and 1/S_m≤1/m. The bound is uniform in the input.

Fix a lookback L. If the window of length L contains a first disjoint DD, compare the actual discrete evolution from that time to the continuous evolution starting from the same discrete density just before those two steps. During the reset both continuous gains are at least 1/2 because the inputs are nondecreasing. After the reset the normalized continuous shape is bounded below by x/2. Over at most L further steps every gain is then bounded below by a positive constant depending only on L: there are finitely many words of that length, all integrating x/2 to a positive mass, with intermediate normalizations at most one. The L1 operator norms are at most one. Iterating the uniform O(1/m) consistency bound and normalizing gives log-gain error O_L(1/m) for this finite window, for m large enough. Compare this continuous path with the stationary path across the same window. If the window has at least J disjoint DD blocks, the ratio argument gives log-gain error O(2^(−J)) after the first reset.

For completeness, bad lookback windows can be controlled without assuming the log gains are uniformly bounded. The renewal blocks consisting of one descending step and the following r ascents have geometric r. The [discrete block lower bound](https://github.com/eliottcassidy2000/math/blob/1e92cc370d8476fd80523460c793f08d90fb864b/research/gilbreath-random-strict-profile-factorial-mean-and-typical-span.md) bounds the negative log of the *product of normalized gains* on such a block by log[32·2^r·r!·(r+2)]. The total positive log gains are o(d) because each gain is at most 1+1/S_m. Thus the contribution of all blocks of length greater than a fixed K to the mean absolute discrete log gain is bounded by the geometric expectation of this cost on those long blocks, tending to zero. An unfinished final block causes o(d) error: the longest geometric run up to d is O(log d) almost surely by the union bound and Borel–Cantelli. In the remaining short blocks, each log gain is bounded in absolute value by a constant depending on K, by the block product bound and the upper bounds for other gains. The stationary process has the same tail control from its integrable age estimate.

Now for fixed J the bad-window frequency tends to its Bernoulli probability, which tends to zero as L→∞. First discard long age blocks using K, then choose sufficiently large J and L, and use the uniform finite-window error as m→∞. This shows the mean absolute difference between discrete and stationary log gains tends to zero. The stationary ergodic average is χ. Since the product of the discrete gains is S_d/d!, the claimed limit follows.

This argument does not evaluate χ numerically or assert that the earlier explicit upper bound attains it.
