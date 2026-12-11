# The second-order late-carry Hausdorff threshold is sharp

2026-12-11. Let τ>1, a=log(1+τ), C*=1/(2a), and L_r=log log(1/r). In the late-address set E_τ of Erdős #50, consider

    g_c(r)=r^(1/τ) exp[C* L_r² − c L_r log L_r].

[The widened reciprocal-prime tree](kaczynski_erdos50_critical_log_square_gauge_infinite_20261211.md) gives infinite measure for c<1/a. The following proves **zero** measure for every c>1/a. Thus the L log L correction has exact coefficient 1/log(1+τ), apart from equality at that coefficient. The argument uses two stopping thresholds: a coarse one permits a cheap first discard, after which constrained tree growth makes a finer discard inexpensive.

## Discard infinitely many extreme jumps

At prefix denominator B, set L=log log B and choose fixed A₀>τ C*. Call a jump extreme if p>B^τ exp(A₀ L²). All continuations after such a jump lie in one endpoint interval of diameter O(B^(−τ) exp(−A₀ L²)). Its gauge cost is at most

    B^(−1) exp(−γ L²)

for a fixed γ>0 and all sufficiently large B. As in Euler's prefix count, the weighted number of all finite prefixes with denominator B≤X is O(log X): its squarefree product Q satisfies Q≤2 B², and summing reciprocal weights over all subsets of primes up to 2X² gives a Mertens product. Partitioning L into unit bands shows the above costs are summable. The cover of the limsup of extreme jumps then has zero gauge measure. Henceforth start at a fixed, sufficiently large prefix in the remaining set after which no extreme jump occurs; take a countable union of such starts at the end.

## Bound the weight growth in the constrained tree

Put W(B)=g_c(B^(−τ)). For any legal child with p≤B^τ exp(A₀ L²), the child B'=B(p−1) has

    L'=L+a+O(L² exp(−L)),
    W(B')/W(B) = [1/(p−1)] exp[L−ca log L+O(1)].

The second formula follows by taking the finite difference of C*(L+log τ)² − c(L+log τ)log(L+log τ); the power gauge contributes exactly 1/(p−1). The estimates are uniform. The sum of reciprocals over the coarse allowed band is O(L² exp(−L)) by Mertens partial summation, so total child weight is at most K L^(2−ca) W(B).

At depth j, all L values are L_start+aj+O(1), with a uniform O(1) because the increment errors are bounded by a summable exponentially decreasing sequence. If L_j=L_start+aj, the total prefix weight at depth j is at most

    exp[((2−ca)_+/a+o(1)) L_j log L_j].

This estimate also applies when the exponent 2−ca is negative, by replacing the local multiplication factor by its maximum with one before summing logs.

## Finer discard, then contraction

Choose A>0 such that A/τ>(2−ca)_+/a. Call a jump moderately far if p>B^τ exp(A L log L). Group all these children of a given prefix in one interval of diameter O(B^(−τ) exp(−A L log L)). Its cost is at most

    W(B) exp[−(A/τ) L log L + O(1)].

Indeed the change in L_r relative to L+log τ is only O(L log L exp(−L)). The preceding generation-weight bound now makes the sum of these cover costs over all depths convergent, so the limsup of moderately far jumps in the coarse constrained tree also has zero gauge measure.

For all remaining addresses start again at a fixed prefix beyond their last moderately far jump. The next-prime reciprocal sum from B^τ to B^τ exp(A L log L) is O(L log L exp(−L)); hence the total child weight is at most

    K' L^(1−ca) log L · W(B).

When c>1/a this factor tends to zero. Use one continuation interval at each prefix of a late generation; its diameter is O(B^(−τ)) and its gauge cost is O(W(B)). The total cost tends to zero by the contraction, and so does the maximal diameter. This closes the upper bound without assuming the original Erdős #50 derivative conjecture.
