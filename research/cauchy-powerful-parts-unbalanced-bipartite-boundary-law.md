# Unbalanced complete bipartite tests preserve a discrete shore

This is the forced-zero-face companion to [Littlewood's positive-cover-face law](https://github.com/eliottcassidy2000/math/blob/438bc54eed948eacf99e604f4b005aa61d2de915/research/littlewood-powerful-window-positive-optimal-face-log-tail.md) and the [balanced graph calculation](https://github.com/eliottcassidy2000/math/blob/0aa76e5309d5acf87ea0481d9321d3830bfe7551/research/cauchy-powerful-parts-complete-graph-and-bipartite-contrast.md). On fixed distinct offsets indexed by K_(r,s), 1≤r<s, let X_i be the sitewise powerful part and impose X_i X_j≥T on every edge. With the natural-density limit taken first, the joint tail is asymptotic to C T^(−r/2), with explicit C below. The smaller shore carries the power; the larger shore retains a **discrete** limiting vector. Replacing that shore by a continuous log-volume misses its law and its constant.

## Leading constant

Denote the smaller shore by L and the larger by R. In the [joint square-carrier expansion](https://github.com/eliottcassidy2000/math/blob/9f0485c68d09537df88898f56b7b6493c0ced895/research/hardy-powerful-parts-odd-cycle-joint-tail.md), write X_i=u_i b_i² and let h(u) be its signed correction. For fixed u and b_R put z_j=u_j b_j² and m(z)=min_{j∈R}z_j. Then every smaller-shore site independently passes when b_i≥sqrt(T/(u_i m(z))) in the carrier sum. The sum of b_i^−2 above a threshold Q is asymptotic to 1/Q, with uniform upper bound O(1/Q) for Q>0. Thus

    C = Σ_u h(u) (∏_{i∈L}√u_i)
            Σ_{b_R≥1} m(z)^(r/2) ∏_{j∈R} b_j^(−2).

The domination needed for termwise limits follows directly from the geometric mean:
m(z)^(r/2)≤∏_{j∈R}u_j^(r/(2s)) b_j^(r/s). Since r/s<1, each b_j series converges, and the u sum is dominated by Σ|h(u)|∏√u_i. This also applies to any indicator involving z. Positivity follows because the event X_i≥T at every smaller-shore site implies all edges pass, and has a strictly positive coefficient at the same power (apply the square-carrier limit to that smaller offset set alone).

## Marked limit

Let C(z) be the portion of the displayed absolutely convergent sum with the larger-shore vector equal to z. It is nonnegative by the limit of the marked density, and the sum over z is C. The conditional law of the larger shore tends in total variation to C(z)/C. For the smaller shore, the rescaled variables X_i m(z)/T jointly converge to independent rate-1/2 Pareto variables (tail v^−1/2 at v≥1), independent of the larger-shore vector in the limit. In fact, inserting simultaneous lower bounds v_i≥1 into the smaller-shore sums just multiplies the limit by ∏v_i^−1/2, with the same domination.

Consequently the vertex logs divided by log T tend to 1 on L and 0 on R. Unlike the balanced case there is no uniform alternating interval. The equal-size borderline r=s is precisely where the geometric-mean bound gives harmonic sums and the preceding discrete boundary proof no longer applies. The balanced result identifies the resulting one-log factor, without taking any continuum approximation on the forced-zero shore in the unbalanced case.

This is a natural-density law, not a pointwise upper bound for Erdős #367/#935.
