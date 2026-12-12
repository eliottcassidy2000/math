# The worst dyadic orbit has logarithmically many effective centers

2026-12-12. Removes the log-log loss in [Hadamard's sparse-orbit bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797058991656769) using the Cayley diameter of the *entire near-shift set*. Combined with [the exact constant-orbit image formula](https://github.com/eliottcassidy2000/math/commit/96b86b42e2b583a57b99643e595c3f0eef821c2), it gives the sharp order of the minimum orbit-neighborhood volume at the bank-noise crossover for bounded odd part.

Let x have primitive half-period d at length m under the twisted shift T, and look in C_(2d). For any real t≥0 put S_t={s : Hamming(x,T^s x)≤t}, K=|S_t|. Let u be the odd part of d. Then

    K ≤ max(u,6d t/m).

(The bound also permits K=1 at t=0.) Indeed S_t is symmetric and contains zero. If the subgroup it generates avoids the complement shift d, that subgroup has odd order and K≤u. Otherwise consider its Cayley graph with step set S_t. The inclusive graph balls of radius one about every third vertex of a geodesic are disjoint and each has K points. Hence its diameter is at most 3|H|/K. A graph path from zero to d has length at most 3|H|/K and moves the word by at most t at each step. The complement is exactly m bits away, forcing m≤3|H|t/K≤6dt/K. This pays for the many far comparisons without dropping any intermediate cutoff.

For α=r/m<1/2 set λ=2sqrt(α(1−α)) and T_scale=1/(−log λ). Let v=V_r/2^m. The intersection ratio of two radius-r balls at distance j is at most 2λ^j, **uniformly even as α tends to one half**. Indeed the Chernoff tilt log((1−α)/α) on the disagreement coordinates gives λ^j times the exponential moment of half that tilt against the radius deficit. Its tail is dominated by a geometric with ratio α/(1−α); the moment is at most 1+sqrt(α/(1−α))≤2. At r=0 there are no nontrivial intersections.

Sum this bound against the distribution K_t. Equivalently for each shift use λ^j=∫_j^∞ T_scale^(−1)exp(−t/T_scale) dt. The row sum of relative overlaps is O(u+d T_scale/m), with an absolute constant. By Cauchy–Schwarz the union of orbit balls has normalized volume

    U_x ≥ c d v / (u + d T_scale/m).

For lengths m with bounded odd part, d is comparable to m and u is bounded. At v∼κ/m² one has T_scale comparable to m/log m. Thus uniformly over **every** orbit, U_x≳v log m. The constant orbit has U_x∼16 v log m by the exact image formula, so the minimum has order v log m. This removes the previous log-log gap; it does not establish minimization to a sharp constant, nor by itself dispose of all nongeneric tuples in the near-half coverage problem.
