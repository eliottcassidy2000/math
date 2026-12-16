# Pell first-passage tails have a lattice-dependent prefactor

Keep both length-32 square joins on a Pell rung k and use either the limiting height law or a complete exponent bank high enough that coefficient crossings are actual. The [Gaussian first-drop law](https://github.com/eliottcassidy2000/math/blob/895fcb5d17215bcb9f7afa5c6553334545eff864/research/collatz-pell-growing-rung-gaussian-first-drop.md) and [sharp-order tails](https://github.com/eliottcassidy2000/math/blob/d58a785f59110bd501aee64fb539b41357a0cc77/research/collatz-square-marked-pell-transition-sharp-tails.md) use the walk with steps 1 and 1−ℓ, ℓ=log₂3, equally likely, and credit h=k log₂(9/8)+log₂3−3. Write τ=inf{j:S_j>h}; replacing the strict inequality by the nonstrict one has no effect on these Pell credits. The estimates below give the **exact leading multiplier relative to a binomial atom** as h/q tends to a fixed a∈(0,1), a≠μ=1−ℓ/2. The multiplier can jump with the lattice phase, so replacing it by a universal constant loses information.

Let p=(1−a)/ℓ, ρ=(1−p)/p, and W_p=sup_{j≥0}(−R_j), where R starts at zero and has independent steps 1 and 1−ℓ with odd-step probability p. This tilted reversed walk has positive drift a. Let B_q be binomial (q,1/2).

### Rare early drop: a>μ

Let m₀=ceil((q−h)/ℓ)−1 be the largest odd count with S_q>h, and r_q=q−ℓm₀−h∈(0,ℓ]. Then
```
P(τ≤q) / P(B_q=m₀)
  = Σ_(i in Z) ρ^i P(W_p > ℓ i − r_q) + o(1).
```
The error tends to zero even if r_q crosses a jump. The terms i≤0 sum to ρ/(ρ−1), the usual binomial-tail multiplier. The positive i terms are additional genuine first crossings followed by fallback. In fact for any h≥0 and q, the total early-drop probability is between the endpoint tail and twice that tail: after the first jump above h, the remaining fair walk has probability at least one half to be nonnegative by binomial symmetry.

### Rare late drop: a<μ

Let m₁=ceil((q−h)/ℓ), the smallest count with S_q≤h, and δ_q=h−(q−ℓm₁)∈[0,ℓ). Then
```
P(τ>q) / P(B_q=m₁)
  = Σ_(i≥0) ρ^i P(W_p ≤ δ_q + ℓ i) + o(1).
```
Here ρ<1. In either regime the formula and Stirling recover the previously proved exponential rate and q^(−1/2) factor. They additionally identify the correction for requiring the whole path rather than its last point.

### Proof and control of the infinite sums

Given B_q=m, reverse the q increments and call W_q the largest negative partial sum of that reversed word, including the empty prefix. The exact original maximum is S_q+W_q. This gives the displayed thresholds for m=m₀+i or m=m₁+i. For every fixed i, the first L reversed bits converge in total variation as q→∞ to independent bits with odd probability p, for every fixed L. The convergence of the W_q laws is uniform over threshold values. Indeed, conditional on B_q=m, a j-step prefix is a sample without replacement. At any θ>0 its negative exponential moment is at most
```
[(1−m/q)e^(−θ) + (m/q)e^((ℓ−1)θ)]^j.
```
This elementary bound follows by maximizing an elementary symmetric mean at fixed arithmetic mean (averaging any two unequal positive entries does not decrease it). For sufficiently small θ the bracket is below one uniformly near p. Hence steps beyond L change a threshold test at z≥0 with probability at most a constant times e^(−θz) times a geometric tail in L. For negative z the early threshold event is already true. Finite-prefix total variation now handles moving phases without needing a non-atomic maximum distribution.

The binomial atom ratios at fixed i converge to ρ^i. On the late side, the successive ratios are uniformly below one, giving dominated convergence. On the early side, this also disposes of negative i. To dominate positive i up to εq, use θ slightly larger than log(ρ)/ℓ. At θ₀=log(ρ)/ℓ the bracket at p is 1/M, where M is the fair-step positive exponential moment at θ₀ and M>1. Thus θ can be chosen with bracket still <1, uniformly for compositions close enough to p, and e^(−θℓ) beats the growing atom ratios. The exponential bound on W_q gives a summable majorant. Finally i≥εq implies the endpoint is Ω(q) below h. A crossing must then have occurred Ω(q) steps before q, since each remaining step drops by at most ℓ−1. For such crossing times apply the positive fair tilt at the endpoint rate: each earlier time j contributes at most exp(−qJ_q) M_q^(j−q), where J_q is the endpoint binary relative entropy and M_q stays bounded away from one. The total is exponentially small relative to the relevant binomial atom. This proves both formulas.

The dependence on phase is genuine: P(W_p=ℓ−1)>0. Take an odd first step, then a sufficiently long run of even steps and use the exponential bound to keep the remaining walk from undoing that run. Thus the early multiplier has a jump at r=1 and the late multiplier has a jump at δ=ℓ−1. These are statements about sorted families of marked seeds, with both original joins held fixed. They do not guarantee the first drop of any one seed.
