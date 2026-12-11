# Neutral pairs see exactly reflection sums on one HJ two-run

[Hadamard's pair-only reconstruction](https://github.com/eliottcassidy2000/math/commit/cd55dd92691faf67525d593c89b68a83c920b32b) handles chains with no interior coefficient two. At the opposite extreme, when every interior HJ coefficient is two, the endpoints can be arbitrary and the entire pair bank still has exact rank ceil(r/2). With both intercepts known, it sees precisely the reflection sums of the interior response coordinates and misses their antisymmetric differences. A minimal number of explicit neutral triple comparisons recovers those differences. This is an exact toric calculation.

Let r>=2 be the number of HJ indices, and number the horizontal gaps in *increasing* order, H_i=1+a i for 0<=i<=R=r-1, where a is the last HJ coefficient minus one. The first HJ coefficient minus one is b, and d=b H_R+a. In this order let e_i be the coordinate vector and let g(w) be the HJ greedy gap vector of the weight w. The entire family of neutral-pair vectors P(w)=g(w)+g(d-w) is

    P_* = b e_R + a e_0,
    P_* - e_0 - e_R + e_k + e_(R-k),    1<=k<=R-1.

Both repeated central terms count twice if k=R-k. All these vectors occur, and there are no others.

Proof: write w=Q H_R+v with 0<=v<H_R. If v<=a, the complement is (b-Q)H_R+(a-v), and the low remainders are both carried by units. This gives P_*. If v>a, write v=1+a k+s with 1<=k<=R-1 and 0<=s<a. The complement is (b-Q-1)H_R+(1+a r-a-v), equivalently its low remainder is 1+a(R-k)+(a-1-s). The two low remainders each use one indicated larger gap followed by unit gaps. Thus their combined unit count is a-1 and the claimed formula follows. Take w=H_k to realize each second row. The reflection-pair sums have disjoint coordinate supports, so they and the baseline have the claimed span.

## Repair just the antisymmetric coordinates

For an unknown product direction x, write z=Kx/d in the Green kernel notation of [the mixed-probe theorem](./kaczynski_habiro_green_length_reconstruction_minimal_mixed_probes_20261211.md), ordering coordinates consistently with H_i. A neutral context with gap vector s reads its mixed increment z dot s. The two axis intercepts determine z_0,z_R, so the pair formula is exactly a measurement of each z_k+z_(R-k). In particular the blind space with these two intercepts known has dimension floor((r-2)/2), with endpoints zero and opposite interior coordinates negating each other.

For each i=0,...,floor((r-2)/2)-1, compare the neutral triple (a,H_i,d-H_(i+1)) with the neutral pair (H_(i+1),d-H_(i+1)). Its gap difference is

    a e_0+e_i-e_(i+1),

since H_(i+1)=H_i+a and a is greedily a units. This gives z_i-z_(i+1) after subtracting the known a z_0, and recovers the left half of the antisymmetric unknowns starting at z_0. Pair sums recover the right half. The number of triple comparisons is minimal among extra fixed linear probes with intercepts and all pairs known: fewer cannot kill the displayed rational kernel, and an integral multiple of a kernel vector can be realized as a difference of two nonnegative gap vectors with neutral weights. The lift uses only two- and three-module contexts; no large packed context is necessary on this family.

Archive checks: [the palindromic endpoint involution](https://github.com/eliottcassidy2000/math/commit/e653c602bfb9c9062b805a3218c7452f1d422dec) suggested testing reflection sums explicitly; the [odometer carry clutch](https://github.com/eliottcassidy2000/math/commit/795ad2932176dfd59a67b866feaa65d8de4b692f) suggested separating the below-threshold remainder from the wrap; the [Keller cusp selection rule](https://github.com/eliottcassidy2000/math/commit/a111541b2772330e3edfec21eff98239023a4c48) suggested choosing just the marked probes that resolve the residual family.
