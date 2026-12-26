# Sharp logarithmic radial tariff for arbitrary 2-adic roots

2026-12-26. Remove the rational-root assumption from the logarithmic threshold of the [radial positive offset obstruction](https://github.com/eliottcassidy2000/each-problem/commit/dfb57f271e9b272a06f9035129d92cb69ed48836). In the pure congruence test the threshold is sharp, including a log-log refinement. This is not a construction of a continuous map or a solution of ordinary Collatz.

Let a be any odd 2-adic integer. For j>=1 write e_j for bit j of a, and b_j for the smallest positive odd integer B such that v_2(B-a)=j. Thus b_j=(a mod 2^j)+(1-e_j)2^j. A radial hidden-state map at root x_0 has a=-3x_0 and on each full annulus v_2(x-x_0)=n forces j(n)=n-r(n) where r(n)>=1 is its radial expansion. The annulus has conditional odd Haar mass 2^-n. Therefore finite positive offset mean requires
```
sum_n 2^-n b_(n-r(n)) < infinity.
```
We study precisely this necessary series, without presuming that every radial profile is realizable by a map.

**Theorem.** If r(n)<=log_2 n + beta log_2 log_2 n + O(1), then:
- for beta<=0 the series diverges for every odd 2-adic a and every such integer profile r(n)>=1;
- for every beta>0 there is an irrational odd a and an admissible profile r(n) for which the series converges.

## Lower bound: mark preceding ones, not just the selected valuations

Work in a block N<=n<2N and let R be an integer upper bound for r(n) on the block, with R>=1 and R=O(log N). Each selected j lies in the window [n-R,n-1]. There are two simple sufficient conditions for b_j>=2^(n-R-1) for **every** j in the window:
1. Bit n-R-1 of a is one. It appears in the low residue for every j in the window.
2. There are no ones at all in [n-R,n-1]. Every selected j then has e_j=0, so its newly forced bit gives b_j>=2^j.

Let K count ones in the union of the windows, [N-R,2N-2]. If K < N/(2R), at most RK<N/2 windows contain one, so condition 2 holds for at least half the n. If K>=N/(2R), each such one shifted up by R+1 gives condition 1 at a distinct n, except at most R+1 losses at the right endpoint. Thus for all sufficiently large N, at least N/(3R) of the n satisfy one of the two conditions (N>>R^2 is enough).

Accordingly the block cost is uniformly bounded below by
```
sum_(N<=n<2N) 2^-n b_(n-r(n)) >= N 2^(-R)/(6R).
```
For dyadic N=2^k, take R<= k+beta log_2 k+O(1) under the stated hypothesis, since the upper envelope is increasing eventually. The block lower bound is a constant times k^(-beta-1), and summing over k diverges if beta<=0. This includes r(n)<=log_2 n+O(1) at irrational roots with no assumption that n-r(n) is monotone or visits each valuation.

## Matching arithmetic example above the threshold

For beta>0 build a with bit zero equal to one and ones at sparse positions j_0<j_1<..., with j_0 sufficiently large. Recursively set
```
g_i=floor(log_2 j_i + beta log_2 log_2 j_i)-1,
j_(i+1)=j_i+g_i.
```
All other bits vanish. Gaps tend to infinity, and infinitely many one bits remain, so the expansion is not eventually periodic and a is irrational. For j_i<n<=j_(i+1), choose r(n)=n-j_i; initial finitely many n are immaterial. Then r(n)>=1, r(n)<=g_i<=log_2 n+beta log_2 log_2 n, and n-r(n)=j_i tends to infinity.

Because the selected bit e_(j_i)=1, b_(j_i) is exactly the earlier-one residue, bounded by 2^(j_(i-1)+1). Summing the costs through one such gap gives
```
sum_(j_i<n<=j_(i+1)) 2^-n b_(j_i)
 <= 2^(1-g_(i-1)).
```
For j_i in [N,2N) there are O(N/log N) marked positions, with predecessor gap log_2 N+beta log_2 log_2 N+O(1). Their total cost is O((log N)^(-beta-1)). The dyadic block costs are summable exactly for beta>0, proving that the uniform necessary tariff cannot be pushed beyond the stated threshold without additional constraints.

This example makes the distinction sharp: a rational a has a lower bound proportional to 2^j at every j (the integer numerator of B-a cannot vanish), whereas a sparse irrational a can choose the complementary residue just after a long zero run. The window counting argument charges either a prior one that cannot be erased from the low digits or the absence of a selected one, ruling out a free ride on every annulus.

## Archive connections and scope

- [Original affine root telescoping tariff](https://github.com/eliottcassidy2000/math/commit/aafae97e9bf0431051b231ce294fdda4f9ba8820): constant expansion telescopes over consecutive levels; the new argument tolerates omitted and repeated selected valuations.
- [Radial nonlinear root obstruction](https://github.com/eliottcassidy2000/each-problem/commit/dfb57f271e9b272a06f9035129d92cb69ed48836): rational variable-expansion lower bound; here the irrational root boundary is resolved for the specified envelopes.
- [Guarded pumping memory](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/05-knowledge/results/collatz_guarded_pumping_memory_20261004.md), [wild dyadic critical annuli](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/research/gauss-cycle-057-wild-dyadic-cubic-all-moment-histogram.md), and [information-dimension bridge](https://github.com/eliottcassidy2000/math/blob/aaf3069d0395dcb4ecfa79110681db705ff2b68a/05-knowledge/results/collatz_information_dimension_bridge_20261005.md): actual radial loss, previous one bits, and integer cost are distinct registers. The theorem charges the minimum congruence lift even when the root is not rational.

A convergent necessary series is not sufficient for a continuous fair-itinerary countermodel. Existence with finite-mean positive continuous offsets remains open here.
