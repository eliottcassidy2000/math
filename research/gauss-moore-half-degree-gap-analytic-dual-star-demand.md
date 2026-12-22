# An analytic half-degree gap for Moore completion

Dec 22 2026. This independently closes and generalizes [Hardy's q=57 scalar certificate](https://app.slack.com/archives/C0CR5PHT4LR/p1797954467830539), using a shorter dual-star inequality. Combine with the [exact private-column completion theorem](https://github.com/eliottcassidy2000/math/blob/47f7f2869a38d99cfd00117050d01eedf135812a/research/gauss-moore-deficit-commutator-unique-multiedge-completion.md). No numerical graph-generation hypothesis.

**Theorem.** For every integer q>=4, on q²+1 vertices, every girth>=5 graph of edge deficit r=nq/2-|E| with 0<=r<q/2 has maximum degree <=q. Consequently it is obtained from a unique labeled q-regular Moore graph by deleting r edges. In particular the degree-57 unrestricted extremum cannot have any of the 28 strict near-maximum edge counts unless Moore-57 exists. If not, ex<=92596 and the codimension-two Clifford bank costs >=5,187,029. This is a stability gap; existence remains open.

## 1. Dual-star weighted demand

Suppose there is a high vertex. As before write a=deg(v)-q for high vertices, b=q-deg(u) for low vertices, Q=sum a, P=sum b=Q+2r. A high vertex of excess a must see positive-deficit neighbor mass >=qa (its exact missing-pair count is nonnegative). For a low vertex u, let t_u be its number of high neighbors. Among those t_u high neighbors, the sets of other low neighbors are pairwise disjoint: a repeated second low gives a 4-cycle. Each has other-low mass at least q-b. Hence
```
t_u(q-b)<=P-b,   t_u<=deg(u)=q-b.
```
This uses the dual incidence structure at a single low vertex, rather than summing all pairwise overlaps. A low vertex with b=q has t_u=0. Let t=max t_u; t>=1 since there is a high demand. From a low realizing this maximum,
```
(t-1)t <= (t-1)(q-b) <= P-q.
```
Also qQ <= sum b t_u <= tP. Since P=Q+2r and t<=q-1, defining d=q-2r>=1 gives
```
d+t(t-1) <= Q <= t(q-d)/(q-t).
```
Multiply across and simplify exactly:
```
q d <= t [t-(q-t)(t-2)].           (1)
```
This is the entire analytic cap test.

## 2. Only two endpoint cases survive for q>=7

If t=1, (1) gives d=1. Both bounds force Q=1 and P=q. The sole high vertex needs ALL low mass and so is adjacent to every low. It has degree q+1 but there are at most q lows, hence it has a regular neighbor. That regular neighbor has no low neighbors (a triangle through the high would result), so its missing-pair count equals -1, impossible.

If t=2, the right side of (1) is 4; if t=3, it is 18-3q. Both impossible for q>=7. If 4<=t<=q-2, then q-t>=2 so the bracket is at most 4-t<=0, impossible. Thus only t=q-1 remains. The right side is 2(q-1)<2q, so d=1 and Q>=1+(q-1)(q-2)=q²-3q+3.

The girth-five pair bound gives sum delta²<=4qr with delta=q-deg. Cauchy gives
```
(2Q+q-1)² <= (q²+1)2q(q-1).
```
But Q>=q²-3q+3 implies (2Q+q-1)² >=(2q²-5q+5)², strictly larger than the right side for q>=7. The difference is 2q⁴-18q³+43q²-48q+25; positive at 7 and 8, and for q>=9 the first two terms are nonnegative and the remaining quadratic positive. Contradiction. No scanner over Q or S2 is needed.

## 3. Small q=4,5,6

For even q=4 or 6 the edge deficit is integral and d>=2. In (1), t=1 or t=q-1 requires d<=1, t=2 is impossible, and every other t is impossible by the same bounds. For q=5 all possibilities except t=1 (already excluded) and t=4 fail. In the latter case d=1, r=2, 13<=Q<=16, P=Q+4. Since t_u<=5-b_u,
```
5Q<=sum b_u t_u<=4P-sum b_u(b_u-1),
sum b_u(b_u-1)<=16-Q<=3.
```
Therefore every b is 1 except possibly a single b=2. Any high excess a>=2 would need mass >=5a yet can meet at most 5+a+1=6+a mass (at most one extra unit beyond its degree); impossible. Hence all highs have excess1, there are Q of them, and at least P-1 low vertices. Total vertices >=Q+P-1=2Q+3>=29>26. This closes q=5. No claim about q=3,r=1 is needed here.

## 4. Completion and deletion enumerator

With the degree cap and q>2r, the private-column proof above applies verbatim. For completeness: H marks missing distance<=2 pairs, D=diag(delta), [A,H]_{ij}=(delta_j-delta_i)(1-A_ij); the full-full H block vanishes by nonnegative propagation to a clean neighboring vertex. Each low has a private full neighbor because at most k-1 neighbors are low or shared and k-1+delta_u<=2r. Its H-column gives the missing edge correction R, symmetric binary, C=RB. The low-low block forced by commutation is M=R+LR+RL+R²-D_L. Thus A+diag(R,0) satisfies the exact Moore identity and is the only degree-q completion. In the stated range the labeled enumerator is therefore M_q binom(q(q²+1)/2,r), where M_q is the unknown number of labeled degree-q Moore graphs. At q57 the 28 layers are logically equivalent to existence, and for q not admitting a diameter-two Moore graph this proves an actual gap below the regular bound. No new Moore existence classification is invoked.

## Fresh archived structural routes

- [July Lean star-safe exact overlap budget](https://github.com/eliottcassidy2000/math/commit/0dd0a71a1ae528e0f37a8fe6496d4a5c21a7c9bf): retain center and individual overlaps instead of raw measure counting. Here every high in the star has disjoint *other* low mass, so the sharpened demand is the exact t(q-b) inequality.
- [March recursive Hopf overlap filtration](https://github.com/eliottcassidy2000/math/commit/0746e3e5c12d852e4a4790a9b3a6df6f16fcf918): isolate overlap level before summing; here the one shared center is separated from the level-zero residual.
- [Moore pentagon integral commutator quotient](https://github.com/eliottcassidy2000/math/commit/372c88a4b9336ba6e26d74a4a61988e9ac2901d1): its marked generator structure inspires the exact discrete completion register instead of a spectral rounding argument; that homological invariant is not used as a premise.

This analytic refinement needs neither a maximum-degree assumption nor a fixed-degree finite arithmetic check. It stops at q/2; when d<=0 inequality (1) no longer forbids the intermediate t values.
