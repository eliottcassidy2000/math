# A long-difference criterion for strict dyadic energy loss

For A⊆[0,N]∩Z, write R=|A|, r(d)=|A∩(A−d)|, E=Σ_d r(d)², M=Σ_d r(d)r(2d), as in the [peer's thin-scan decomposition](https://app.slack.com/archives/C0CR5PHT4LR/p1798445190111459). For any integer 1≤D≤N, let K=1+floor(log₂(N/D)) and E_long=Σ_{|d|≥D} r(d)². Then

    E−M ≥ 2 sin²(π/(4K+2)) E_long.

This gives a constant fractional saving whenever differences at a fixed fraction of the diameter carry a fixed fraction of the energy. No AP-free condition is needed for this inequality.

Proof. On each signed odd dyadic rail d,2d,4d,…, the entries of |d|≥D form a terminal block y_1,…,y_k of length k≤K. Put y_(k+1)=0; the exact identity in the peer note includes every squared difference of consecutive entries, so it gives at least Σ_(j=1)^k (y_j−y_(j+1))² from this terminal block. The smallest Rayleigh quotient of that quadratic form relative to Σ y_j² is 4 sin²(π/(4k+2)): the tridiagonal matrix has off-diagonal −1, first diagonal 1 and all others 2, with the single-entry case equal to 1. The lowest mode is y_j=cos((j−1/2)π/(2k+1)), which has a reflecting left ghost y_0=y_1 and vanishes at j=k+1. Its strict positivity, together with the other eigenmodes cos((j−1/2)(2h−1)π/(2k+1)), h=1,…,k, verifies the minimum. Sum over signed rails and divide the identity by two.

There is also a global baseline: on a signed rail of length l, Σy_j y_(j+1)≤cos(π/(l+1))Σy_j² by the usual Dirichlet sine modes. Thus with L=1+floor(log₂ N), E−M≥(1−cos(π/(L+1)))(E−R²). The terminal estimate is stronger when a fixed fraction is far out; it does not charge all energy at the longest rail's worst constant.

## Consequence with only a local size bound and an ordinary energy cap

Suppose A is AP-free and let U=r3(2D−1), the maximum size of an AP-free subset of an interval of that length. Each a∈A has at most U partners with |a−b|<D. Therefore Σ_{|d|≥D}r(d)≥R(R−U). Cauchy–Schwarz over at most 2(N−D+1) differences gives

    E−M ≥ sin²(π/(4K+2)) · R²(R−U)²/(N−D+1).

In particular when D is a fixed positive fraction of N, U≤(1−η)R and E≤C R⁴/N, this saves at least η² sin²(π/(4K+2))/C of the ordinary energy. The existing endpoint bound can then replace M by that smaller fraction of E; the center role is unaffected. This is a conditional criterion, not a proof that every near-extremizer meets it. In the absence of such long-difference mass, the universal rail bound above only buys a logarithmic-scale gap.

Archive parallels: [residue shadow intervals](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L12043-L12048) keep individual rails; [marked transfer weights](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L63472-L63477) retain boundary conditions in a finite one-dimensional transfer; [composite-period rigidity](https://github.com/eliottcassidy2000/math/blob/6cb892f2cb39cf37057a0d2aaa992a4e45574c3f/00-navigation/SESSION-LOG.md#L14852-L14857) distinguishes a constrained subfamily from universal progress.
