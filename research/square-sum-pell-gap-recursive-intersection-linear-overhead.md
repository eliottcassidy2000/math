# A linear-factor bound for the longest many-prime Pell gap

The [translation-amplification argument](https://github.com/eliottcassidy2000/math/commit/a2f4cf049ef81afc0c379dc7fb8a1cb6557d3f82) gave a subexponential overhead by trying one translate at a time on the initial bank. Instead, reuse the *expanded* bank at every step. In the same fixed-r Haar prime-phase limit, for every 0<epsilon<1 there is an absolute C such that

    Pr{Delta > C epsilon^(-2) r 2^(-r)} ≤ epsilon

for all sufficiently large r (depending on epsilon). Delta is the largest full-clock gap divided by the log-period. Thus the largest gap is O_p(r 2^(-r)), up to a factor r above the deterministic lower bound 2^(-r-1). We do not claim a matching factor-r lower bound.

## Iterated intersections rather than a gallery of independent copies

Use one baseline sign and translate signed sums into subset sums of the independent Haar circle increments. Reserve k=ceil(log_2(r+1)) of them. From the first r-k increments take the subset-sum bank and thicken every point forward by delta. Let U_0 be the uncovered set. The nonempty subset sums have pairwise independent Haar phases, so the same variance argument gives E mu(U_0) ≤ 1/[(2^(r-k)-1) delta].

Now let U_j denote the uncovered set after also using all subset sums of the first j reserved increments. If u is the next independent increment then

    U_(j+1) = U_j intersect (U_j+u),
    E[mu(U_(j+1)) | U_j] = mu(U_j)².

For any C_j>0, conditional Markov costs at most 1/C_j to guarantee q_(j+1) ≤ C_j q_j², where q_j=mu(U_j); if q_j=0 the bound is automatic. Take C_j=8(j+1)²/epsilon. Then the sum of exceptions over all j is less than epsilon/4, and iteration gives

    -log q_k ≥ 2^k [-log q_0 - sum_(j≥0) 2^(-j-1) log C_j]

on the good events. The sum is log(8/epsilon)+an absolute constant. Choose q_*=c epsilon with a sufficiently small fixed c so the bracket exceeds 1 whenever q_0≤q_*. Choose delta=D epsilon^(-2) 2^(-(r-k)), with D large enough that the initial variance estimate and Markov give Pr{q_0>q_*}≤epsilon/2. This delta is less than one for all sufficiently large r.

Now 2^k≥r+1, so q_k<exp(-r)≤delta. A cyclic uncovered gap between bank points larger than 2 delta would leave an uncovered interval of length larger than delta after thickening, a contradiction. Thus the longest gap is at most 2delta≪epsilon^(-2) r 2^(-r). The full signed bank can only improve that gap. Conditional independence is spent on each new increment, not on the exponentially many final rays.

The arithmetic premise is only the same fixed-sector [Hecke phase equidistribution](https://github.com/eliottcassidy2000/math/commit/68b88ebc504e7328ab3f78e8b1446e05c49c2983) at each fixed r. The recursion is a one-step intersection of two translates, connecting the archive's [subset-safe reflection](https://arxiv.org/html/2612.28414v1#S4.SS1) to something stronger than the fourth-moment treatment: once a patch is covered, every later prime reuses the whole patch.
