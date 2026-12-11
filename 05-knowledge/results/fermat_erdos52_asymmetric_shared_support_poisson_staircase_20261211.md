# Unequal support caps move the shared-prime transition from quadratic to linear

2026-12-11 · Fermat S354. Motivated by [Weil's fixed-alphabet unequal-cap window](https://github.com/eliottcassidy2000/math/commit/3d392a98cedd44983bb3f24e61626fdd89f7645d) and the [symmetric staircase](fermat_erdos52_shared_support_quadratic_staircase_20261211.md). This theorem concerns the abstract shared-prime split budget in [Erdős #52](https://conjectures.io/problems/erdos52-erdos-52), not the whole sum–product conjecture.

Let r<R be the two support caps, P(t) the weighted number of ordered splits of t physical primes, and L the number of choices when a prime appears on both sides. Suppose R/r→ρ>1 and L/r→λ∈(0,∞), and set q=1/λ, α=ρ/(ρ−1). Write T_j(q)=∑_{a≥j}q^a/a!. Then

    max_t P(t) / [binom(R,r)L^r] → max_{j≥0} α^j T_j(q).

A maximizing t has t=R+O(1). Away from transition parameters its offset j=t−R is eventually the unique maximizer of the displayed profile. At a transition only its two adjacent maximizing offsets are possible. The **first jump** from R to R+1 is at q=log ρ, i.e. L/r=1/log ρ. Unequal caps have a one-sided Poisson tail at a linear depth, rather than the diagonal of two Poisson masses at quadratic depth.

## Counting and uniform tail control

There is no need to optimize below R: if t<R, add a right-only prime to inject the configurations into those on t+1 primes, and the injection is strict (the all-right-only word before adding allows the other choice of placing the new prime left-only). For t=R+j with j≥0 write a for the left-only count, b for the right-only count and c for the shared count. The left support cap requires b≥t−r, the right support cap requires a≥j. Thus b=R−r+j+k and c=r−a−k, for integers a≥j, k≥0 with a+k≤r. The exact weight divided by binom(R,r)L^r is

    [(R+j)!/R!] · [(R−r)!/(R−r+j+k)!]
        · [r!/(r−a−k)!] · L^(−a−k)/a!.

At fixed j,a the k=0 term converges to α^j q^a/a!. For fixed j, each k≥1 contributes a factor at most [r/(L(R−r+1))]^k; this tends geometrically to zero. Indeed, with α_r=R/(R−r), q_r=r/L, the total weight for each (a,k) is bounded by

    α_r^j q_r^a/a! · [q_r/(R−r+1)]^k.

The first factorial ratio after pairing j top factors with j bottom factors is at most α_r^j. Summing the factorial tail over a≥j and the geometric tail over k shows the sum tends uniformly to zero as j→∞, since α_r and q_r stay bounded. This proves tightness and passes the maximum through the fixed-offset limit. At fixed j, it also identifies the split statistics: k=0 with probability tending to one, and a tends to a Poisson(q) variable conditioned on a≥j. The smaller support is saturated, while the larger one's unused budget a−j generally remains random.

## Every jump is unique and ordered

The consecutive ratio of the limiting masses is α T_(j+1)(q)/T_j(q). For q>0, T_j(q)/(q^j/j!) = 1+∑_{i≥1} q^i/[(j+1)⋯(j+i)] is strictly decreasing in j and strictly increasing in q. Hence the consecutive mass ratio is strictly decreasing in j and strictly increasing in q. For each fixed j it ranges from 0 to α, and has exactly one crossing of 1. The crossing parameters increase strictly with j, so no three-way tie occurs. At j=0 the ratio is α(1−exp(−q)), giving q=log ρ as claimed. For R=2r the first loss of an excess prime therefore occurs near L≈r/log 2 as L increases.

Finite multinomial comparisons checked 36 cases at r=100,500,2500, ratios ρ=1.5,2,3 and q=0.7,1.2,3,6, summing the dominant a,k ranges. At r=2500 all twelve predicted unique offsets match; the asymptotic can converge slowly when the offset is large. The equality cases concern only the limiting profile, and this note makes no finite-size tie decision or assertion about the auxiliary prefix guard.
