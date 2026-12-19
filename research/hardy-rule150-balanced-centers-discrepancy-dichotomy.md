# Rule 150: exact discrepancy dichotomy for public finite seeds

The [stationary center decomposition](https://github.com/eliottcassidy2000/abstract-structures/blob/ebdebb4926d2ecb44e0004b1894abc2b1e587c3d/abstract-concepts/rule150-stationary-center-aperiodicity-and-exact-balance.md) gives a further distinction among its balanced examples: one has uniformly bounded discrepancy on *all intervals*, whereas another at the same minimal radius has logarithmically large discrepancy.

Use the public finite seed and the reported section representation x(Mt+r)=A_r XOR B_r g(t), where g(t)=v_2(t+1) mod 2. Put K=sum(A_r), C=sum((1−2A_r) B_r), let G(n)=sum_{0≤t<n} g(t), and let S(N) count the ones before N. Each coarse block has K+Cg(t) ones. Hence the limiting density is rho=(K+C/3)/M, and the exact aligned discrepancy is

    S(Mn) − rho M n = (C/3) D(n),
    D(n) = 3G(n) − n = −sum_{i≥0} (−1)^i bit_i(n).

Indeed g(2t)=0 and g(2t+1)=1−g(t), so D(2n)=−D(n), D(2n+1)=−D(n)−1, and D(0)=0. For 0<=n<2^k, D(n) has minimum −ceil(k/2) and maximum floor(k/2), by choosing only the even or odd binary positions. Any partial block changes discrepancy by at most M. Thus uniform bounded discrepancy holds iff C=0, and otherwise the extremal prefix discrepancy is of logarithmic order; the two exact aligned extremes above also give the exact aligned interval maximum in absolute value, |C|k/3, among intervals with endpoints in the first 2^k coarse ticks.

For {1,2,5} the eight section codes A+2B are 0,1,1,3,0,2,2,3, so K=4, C=0. Each aligned block has exactly four ones. The double prefix discrepancy within a block lies from −1 to 2 across the two possible g values, and the t=0 block already attains both. Therefore the largest absolute discrepancy over *any* interval of this aperiodic center is exactly 3/2 (attained before the end of its first block).

For {1,2,3,5} the codes are 0,1,1,2,0,1,2,2. K=3 and C=3 still give half density, but aligned discrepancy now equals D(n). Thus this other aperiodic center has the same density and the same radius, but unbounded discrepancy. None of this gives a discrepancy bound for the distinct public Rule 30 orbit or for actual prime inputs to Gilbreath.