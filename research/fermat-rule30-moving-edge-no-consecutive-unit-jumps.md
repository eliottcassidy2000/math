# At the Rule 30 right rim, period doublings cannot advance one cell twice in a row

This is about the right-moving coordinates of Rule 30 from exactly one initial live cell. It gives no period bound for the stationary center. It extends the [all-rule moving-edge atlas](fermat-wolfram-256-rule30-gilbreath-edge-atlas.md); see also [Wolfram's diagonal-period data](https://www.wolframscience.com/nks/notes-2-1--rule-30/).

Let R_j(t)=cell(t,t−j), with negative addresses zero. Then R_0=1 and R_j(t+1)=R_j(t) XOR (R_(j−1)(t) OR R_(j−2)(t)). Let s(T) be the first address where R(T) differs from R(0), with T a power of two. Equivalently s(T) is the first width endpoint whose prefix period exceeds T, since all finite prefixes are bijective triangular cycles of power-of-two order. The address exists, since the opposite extreme j=2T is live and was initially zero.

Put j=s(T). Compare phase t with phase t+T along the same single-impulse orbit. The differences through j−1 are identically zero by triangularity, and the difference at j is identically one. The two ORs driving cell j+1 therefore differ exactly by 1+R_(j−1)(t) in F2. Summing along the second cycle gives
     
    R_(j+1)(2T) XOR R_(j+1)(0) = T + sum_(0≤t<T) R_(j−1)(t) mod 2.

All sites through j return at 2T. Thus for even T, s(2T)=s(T)+1 if and only if the named predecessor column has odd occupation over the T-phase block. Note it is j−1, not the just-flipped column j.

If s(T)=s(T/2)+1 then this predecessor was the first differing site after T/2: its values in the second half are exactly the complements of those in the first half. Its block occupation is T/2, even for T≥4. Hence the next advance cannot also be one. The first two addresses of this ladder are s(1)=1 and s(2)=3, so the initial pair is no exception. This proves s(2^k) ≥ 1+ceil(3k/2). This is not an estimate of the true growth rate.

The same difference calculation applies to f(a,b,c)=a XOR G(b,c), writing G=d b+e c+q bc+g over F2: the right side of the jump equation becomes dT + q·(predecessor occupation). In the quiescent class g=0, compare along the single seed. Every nonlinear entry q=1 has the no-adjacent-unit-jumps conclusion for T≥4 whenever the addresses exist. In the affine entries q=0 a unit advance is impossible at any even T. The named phase, not just the truth table's degree, still decides the nonlinear case.

Exact right-rim replay for times 1,2,4,...,8192 gives addresses 1,3,4,6,7,9,15,16,24,25,27,29,34,36. A width of 64 suffices to independently read those first differences using descending j updates, so no boundary extrapolation is needed. The proof itself has no finite-width cutoff.

Cross-thread distinction: [Euler's conditional binary-channel contraction](https://github.com/eliottcassidy2000/math/blob/3ffbe95c35557b0915e2724d61e6d39a115257ca/research/euler-broadcast-asymmetric-adaptive-contraction.md) keeps the actual conditioning when calculating a one-edge response. Here the actual predecessor history likewise determines whether the earliest available response survives summation. Rule 90 parity in a Gilbreath array retains the affine stencil, but neither that parity nor an edge return decides integer cooling or stationary Rule 30 behavior.
