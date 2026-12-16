# A positive Collatz orbit cannot stay in a thin logarithmic drift strip

This extends [Erdős's bounded nonnegative strip exclusion](https://github.com/eliottcassidy2000/math/blob/879180792ab66870f141cb40ff537ea045121731/research/collatz-narrow-boundary-strip-exact-entropy.md). Let x be positive, let s_t count its odd shortcut steps through t, and write D_t=s_t log₂3−t. Suppose D_t≥0 at every time. Then

`limsup_{t→∞} D_t/log₂ t ≥ c_* = 0.035856760034…`,

where c_* is the unique solution on [0,2 log_3(2)−1] of
`(1+c_*) H₂(log_3(2)/(1+c_*))=1`.
Here H₂ is binary entropy. In particular a true positive seed cannot be confined to the nonnegative boundary strip D_t≤(log₂ t)/32+O(1). This is an actual-orbit exclusion, not a density claim about seeds and not a resolution of Collatz.

**Proof.** Write alpha=log_3 2. Suppose D_t≤c log₂(t+2)+C for some 0≤c<c_* and all t. The affine recurrence in the normalization by 2^D is
`x_{t+1}/2^{D_{t+1}}=x_t/2^{D_t}+e_t/(2·2^{D_{t+1}})`,
where e_t is the parity at t. Since D≥0, each summand is ≤1/2. Thus x_t≤X_N=K(N+2)^{1+c} for 0≤t≤N, with fixed K. The orbit cannot repeat: a positive integer cycle has multiplier <1 (its nonnegative carry is positive if any odd step occurs, and a nonempty cycle of only even steps is impossible), so an eventually periodic orbit would have D_t→−∞. Therefore x_0,…,x_N are distinct.

Set L=floor(log₂ X_N). At time t≤N the next L parities contain at least
`alpha(L−c log₂(N+2)−C)`
ones, since D_{t+L}≥0 and D_t≤c log₂(N+2)+C. Dividing by L, the threshold converges to alpha/(1+c)>1/2. Each length-L word specifies exactly one residue class modulo 2^L, and each class contributes at most three positive integers ≤X_N. By the binomial upper tail bound, the number of possible x_t is at most
`N^{(1+c) H₂(alpha/(1+c))+o(1)} = o(N)`,
contradiction. The threshold function is strictly increasing: its derivative in c is −log₂(1−alpha/(1+c)). This also establishes the asserted unique root. If the limsup were smaller than c_*, we could choose such a c and absorb finitely many initial values into C. ∎

**What is preserved.** The [marked staircase carry](https://github.com/eliottcassidy2000/math/blob/dca66478eaea3a3c100e93386d681baf588cb396/research/collatz-first-exit-greedy-carry-and-marked-boundary.md) pays the real-height growth bill. The dyadic count then charges all N distinct points of the *same* orbit, not N independent choices of parity tape. The argument supplies a quantitative necessary escape rate along any integer shadow that never hits the coefficient wall. It does not exclude faster drift.
