# The ideal phase switch has an exact law at every real price

The [small-price wheel proof](https://github.com/eliottcassidy2000/math/blob/d1d6d8e084f6465a508986e4bceb9443a0e8b274/research/gilbreath-growing-wheel-small-price-quadratic-law.md) compares the true deletion problem to an idealized two-state switch and solves the switch on an integer price grid. The ideal problem is in fact **exactly piecewise linear between half-grid prices**. This eliminates price rounding in that comparison, but not the discrepancy caused by merged gaps.

Take independent fair signs X_i, and maximize the long-run reward per site of Σ_i (λ/2) σ_i X_i − c·number of sign switches, for λ>0 and c≥0. The exact rate is

    J_λ(c) = (λ/2) [ (1−β)/(m+1) + β/(m+2) ],
    m=floor(2c/λ), β=2c/λ−m.

For integer m this is λ/[2(m+1)], including the zero-switch-price endpoint m=0. The interpolation is in c, not in λ.

## Two interlaced chains

Let A,B be the two optimal ending scores and D=A−B. The update is D'=clip(D,−c,c)+λX and the average score accrues (|D|−c)_+/2 per step. Normalize the clipped state to U=(clip(D,−c,c)+c)/λ in [0,W], where W=2c/λ. It moves by ±1 followed by clipping. Each excursion reaches a boundary almost surely: a long enough unanimous sign run forces arrival. When W=m+β with 0<β<1, the recurrent states are

    A_j=j and B_j=W−j,    j=0,…,m.

They are distinct. The walk along each ladder is symmetric, with holding at its near boundary (A₀ or B₀); stepping outward from its far boundary (A_m or B_m) clips to the other ladder's near boundary. Assign probability

    π(A_j)=π(B_j)=(m+1−j)/[(m+1)(m+2)].

The interior balance equations say successive differences are constant; the far boundary gets only half the preceding weight, and the near boundary receives half its own weight, half its next neighbor's weight and half the opposite ladder's far weight. Substitution verifies all equations and the triangular sum on the two ladders normalizes to one. For m=0 the two endpoints both hold or switch with equal probability, giving the same formula.

The positive overshoot of a proposed normalized step is nonzero only on an outward step from A₀ or B₀ (overshoot one) and on the far-boundary step A_m→B₀ or B_m→A₀ (overshoot 1−β). These count distinct directions even when m=0. Multiplying by λ/2 gives the mean score gain

    (λ/2)[ π(A₀) + (1−β)π(A_m) ],

which equals the claimed interpolation. For integer W the single ladder from 0 to W with boundary holding is uniform and produces λ/[2(W+1)], also the interpolation value. Bounded differences between the average and best score do not affect the long-run rate.

This exact law explains the grid-independent quadratic wheel coefficient and gives an explicit ideal benchmark at every real price. The actual subsequence optimizer still has separate merged-gap costs and need not share these half-grid breakpoints.
