# The integer GRH Pick board has a cutoff error independent of board size

The [integer Pick criterion](../05-knowledge/results/grh_real_integer_pick_matrices_20261209/README.md) gives a per-sample tail, while [its inertia law](grh-tournament-pick-exact-negative-index-integer-probes.md) counts off-line reflection pairs. The next step is a common prime cutoff with a certified *matrix* error, not independent edge rounding. Below, this entire error is a scalar row calculation and does not grow with the number of integer probes.

Let x_i be distinct positive reals, set s_i=x_i+1/2, and suppose s_i>1. For a number field K of degree d, let Y be a cutoff on prime ideal norm. Use precisely the same completed logarithmic derivative as in the integer-probe criterion, but omit prime ideals of norm exceeding Y, keeping the full geometric sum for the prime ideals retained. Write K_Y for the cut matrix and K for the full one. Define
    r_i = sum_(N p>Y) log(N p)/((N p)^(s_i)−1),
    b_i = d/(1−2^(−s_i)) · Y^(1−s_i) · [log Y/(s_i−1) + 1/(s_i−1)^2].
For integer Y≥2 the comparison 0≤r_i≤b_i is exactly the Dirichlet-series integral bound in the earlier note. Then on every finite board,
    ||K_Y−K|| ≤ 2π max_i b_i.
Indeed the difference is D_r C + C D_r where C_ij=1/(x_i+x_j). For positive distinct integer x_i, C is a principal submatrix of the Hilbert matrix (or use x_i=s_i−1/2 with integer s_i≥1, to get the ordinary Hilbert matrix exactly). Its norm is at most π by Hilbert's inequality. Neither D_r C + C D_r nor the order comparison obtained by replacing r_i with b_i is necessarily PSD. The operator-norm inequality avoids that mistake.

There is a sharper estimate when the first sample is remote. For x_i≥a>0 separated by at least one and s_i≥s_min, each row of C has squared norm at most (2a)^(-2)+(2a)^(-1), by the integral test. Thus
    ||K_Y−K|| ≤ 2 sqrt((2a)^(-2)+(2a)^(-1)) · b(s_min) / sqrt(1−Y^(-2)).
In fact ||D_r C|| is at most its Hilbert–Schmidt norm, and b(s_min+j)≤Y^(−j)b(s_min). The sum of squares is geometric. Use the minimum of the two bounds when probes are integers.

The Hilbert–Schmidt order b(s_min)/sqrt(a) cannot be improved uniformly for the literal omitted-prime model as a function of a alone (already for K=Q and Y fixed). Put p_0=min{p>Y}, and keep every probe x=a,a+1,... . All entries of the difference are nonnegative, and its first column entry is at least r_0/(2a+j), with r_0≥log(p_0) p_0^(−a−1/2). Thus its norm is at least r_0/sqrt(2a) in the infinite board, by an integral lower estimate. A sharper certified upper bound using the next prime ideal norm n_0 is obtained by replacing the scalar envelope with
    b_*(s)=d[log(n_0) n_0^(−s)+n_0^(1−s)(log n_0/(s−1)+1/(s−1)^2)]/(1−2^(−s)).
For fixed Y and fixed K one also has r_0 asymptotic to M log(n_0) n_0^(−a−1/2), with M the number of prime ideals of norm n_0. Because r_j≤n_0^(−j)r_0 directly in the series, the exact Hilbert–Schmidt proof with r_0 in place of the envelope gives a matching O(r_0/sqrt(a)) upper bound.

## What is arithmetic, and what this buys

If epsilon is either proved bound, K_Y+epsilon I is PSD on every finite board under GRH (for this completion). Conversely, if that inequality holds on every board for arbitrarily large Y, every full board is PSD by taking Y→∞ and hence GRH holds for this completion. The same implication works with a cutoff Y=Y(N)→∞ chosen as slowly as desired for the N-th leading board: restrict to any fixed leading principal block and take N→∞. A negative eigenvalue below −epsilon on a cut board is an unconditional certificate of a negative eigenvalue on the full one. The arithmetical step still required is a *uniform lower bound on the cut matrices* as Y and the board size grow, not increasing the cutoff merely to make the entry errors small.

There is also an inertial version: if, uniformly in the board size along any such diverging cutoff, K_Y has at most r eigenvalues below −epsilon, then the full nested family has at most r negative directions. Restriction and eigenvalue continuity prove this, and the integer inertia law turns it into at most r reflected zero pairs. This does not supply the necessary lower bound; it permits a tournament comparison to certify it without paying an error proportional to the number of vertices.
