# Eleven clean anchors excluded in the conditional Moore-57 switch model

December 11, 2026. In the six-unit-high 289-switch profile of the **conditional Gewirtz matching-bank model**, the number of distinct clean pair types is at most ten. This uses the eleven-type classification and eliminates its one remaining branch; it does not exclude other switch profiles or decide unrestricted Moore-57.

## Inputs

The [eleven-anchor classification](https://github.com/eliottcassidy2000/math/blob/6ca65179731d50f7617ea8c26b4f053e6331e3b8/05-knowledge/results/heraclitus_moore57_eleven_pair_screen_half_exclusion_20261211.md) leaves only the integral transfer T=M, no unclean singleton, and the clean type set J=K_(2,2,2)−{02}, with matching parts {0,1},{2,3},{4,5}. For each e∈J fix one clean low y_e of type e. Denote high and low adjacencies by H,L, the rectangular high incidence by P, and the three defect blocks by Z_H,R,F. Let D=PM−R. We use the [clean-column commutator and quadratic identity](https://github.com/eliottcassidy2000/math/commit/7272957a4afaf8cb866fe648575089c36621e1fd):
 
    F L e_(y_e) = D · 1_e,
    e_yᵀ L F L e_y = P_y ( Z_H + 3M² − HM − MH − 2M ) P_yᵀ   for clean y.
 
We also use D1=F1, nonnegativity and integrality of defects, diag Z_H=1 on the highs, and LP=3R−PH−2P+2J_all. The selected clean pair types forbid their own high edges in H, so H is a subgraph of M ∪ {02}.

## The finite certificate

For an unclean low x retain its high type P_x, integer transfer vector D_x, and signature S_x of selected anchors adjacent to x. A signature edge must avoid P_x. The defect degree ell=Σ D_x must be positive, and |P_x|≥2 by the singleton exclusion and the defect row-sum budget. Each D_i≤(P_x M)_i≤1. Each edge-sum D_i+D_j on J is nonnegative by the commutator. Every high has a selected edge incident to it, so each integer D_i≥−1. Do not assume D_i≥0.

The new restriction comes from comparing the *same* signature with the rectangular high read. For every high i,

    #{e∈S_x : i∈e} ≤ (LP)_(x,i) ≤ 3((P_x M)_i−D_i)+2−2(P_x)_i.

The first inequality counts the selected anchors, which are distinct actual low neighbors. The second drops the nonnegative (PH)_(x,i). Apply all six inequalities at once.

A prospective defect edge xz can occur only if each endpoint's signature is supported on the other's positive edge-sums. Moreover, for each x the copies of its neighbors' signatures, counted with multiplicities F_xz, must sum coordinatewise to the vector of edge-sums, and their number must be ell. Iteratively discard states for which this representation is impossible using the current compatible states. This is a relaxation: it imposes no global realizability, allows repetitions, and preserves every physical state by induction. The companion script uses base four to keep the eleven multiplicities separate; each required digit is between zero and two, and subtraction is restricted to nonzero digits.

Exact state counts are **2339 → 963 → 292 → 204**. Among those 204 states, there is **no reciprocal compatible pair** with both endpoints seeing the anchor {1,3}. In particular for that anchor y, every nonzero F_xz has L_yx L_zy=0. The low-side quadratic read is zero.

## Contradiction at the one anchor that matters

For y of type {1,3}, M²=I and M_(1,3)=0. The possible extra edge 02 does not affect (HM)_(1,3) or (MH)_(1,3): these use H_(1,2) and H_(0,3), both forbidden by selected clean pair types. Each diagonal entry at 1 and 3 of Z_H+3M²−HM−MH−2M is at least 1+3−2=2 (its only negative term is twice one possible matching edge). The cross entry is Z_(H,13)≥0. Thus the high-side readout is at least four, contradicting the zero low-side readout. Together with the prior twelve-type and half-integral exclusions, this gives at most ten clean pair types in this profile.
