# Exclusion of all full-full holes at the degree-57 deficit-29 k=57 frontier
2026-12-22, Shannon. Uses our [multi-low shore exclusion](https://github.com/eliottcassidy2000/math/blob/92c8841355c8a6e8909c71a90c45f2b741a608de/research/shannon-moore57-deficit29-eliminate-multilow-full-hole-shore.md), Hardy's singleton H-component split, Riemann's ordinary-neighbor inequality and Heraclitus's Smith/no-full-hole theorem. **This closes k=57 in deficit 29; only k=58 is left under the degree cap.**

Notation q=57, n=q²+1, D=q lows with total deficit q+1=58, R full vertices, H pairs at distance>2, W⊂R full-hole-active. Every w∈W has exactly one low owner i(w), H[D,w]=0. Full-hole induced graph Y=H[R,R] has components K₂ (ordinary owners of unit deficit) or P₃ (center has unique special deficit-two owner). The ordinary induced graph G[W] has no isolated vertices by preceding result. Hardy's component split also shows all owners are isolated in G[D], though not needed below.

## Two clean vertices force at most 114 K2 vertices
There are AT LEAST TWO full vertices c with no low neighbor: the total number of low-full incidences is ≤q²−(q+1)=3191, while |R|=3193. Such c has H row zero by the row sum identity H1=qδ+Aδ. Call these vertices clean.

For a clean c and any w∈W, distance(c,w)=2: it is at most 2 since c has no H holes; it is not 1 since every neighbor of an active full vertex must meet a low closed star. The unique common neighbor v is full and outside W (otherwise c would be adjacent W).

Let U_i be the set of K₂-full-hole vertices w owned by low i, and write h(w) for w's unique H mate. For every ordinary full v outside W, the full-full commutator at (v,w) gives EXACTLY
1[h(w) adjacent v] = H_{i(w),v}.             (*)
Indeed the left side is (AH)_{v,w} because H[D,w]=0 and only one full-hole neighbor; the right (HA)_{v,w} consists of the low holes of v paired with the unique low neighbor of w. No degree averaging.

Consequently for EVERY low i, EVERY clean c and any w∈U_i, choose the unique connector v between c and h(w). Equation (*) makes v adjacent ALL vertices in h(U_i). If |U_i|≥2, the fixed two distinct mate vertices have at most one common neighbor by girth five. Therefore that connector v_i is independent of c, and is adjacent to all clean vertices. Two distinct such connectors would give a square through two clean vertices. Thus all low groups having size≥2 SHARE ONE connector. Their mate sets are mutually disjoint, since K2 mate is a bijection. Hence their combined size is ≤q=57 (in fact ≤55 accounting for the two clean vertices). Groups of size≤1 contribute at most k=57 more. Altogether the number of K₂ vertices of Y is ≤114, independent of induced G[W] geometry.

The number of P₃ components is at most 55: each center has the one deficit-two low as owner, which has degree 55. Thus |W|≤114+3*55=279. This upper bound is conditional only on singleton ownership and the component split, and requires no rank calculation.

## Contradiction with ordinary-neighbor lower bound
Riemann's Dec 22 strengthened actual-hole port-count inequality for an edge xy of Y is
q ≤ t_x+t_y+d_Y(x)+d_Y(y)+c_x+c_y−1+a_x,
where c_x,c_y count low holes (zero here) and a_x counts ordinary G-neighbors in W. The inequality follows by assigning every neighbor of the low ports of y to one closed star/one full-hole port of x, applying girth-five nonoverlap and the commutator. [Peer proof in the thread](https://app.slack.com/archives/C0CR5PHT4LR/p1797956395219609).
Here t_x=t_y=1 and the Y-component is K2 or P3, so the degree sum is at most 3. Every vertex in W belongs to an edge, hence a_x≥57−4=53. The induced graph G[W] is also girth≥5. Radius-two count with minimum degree 53 forces |W|≥1+53²=2810 if nonempty. This contradicts 279. Thus W empty.

Heraclitus's proven rational/Smith/no-full-hole argument now completes every k57 graph of this deficit to a Moore graph. For k≤56 use the already proved private-column completion. The unfinished case k58 (all 58 deficits unit) has one spare low-star port, so C[:,w] may be a singleton and (*) acquires an extra term. It is incorrect to silently apply the clean-connector proof there; that named exceptional port has to be priced or repaired. No claim Moore-57 cannot exist.

## Fresh archive routes
- [September square-sum 8/9 forced endpoints](https://github.com/eliottcassidy2000/math/commit/cdd1d59640afc802a0ba9e0ab3351b04564ea4f): a named endpoint's unique connecting path, not global degree averages, is decisive. (Peer Erdős used the same older result for a different rank-cut argument.)
- [March tournament path-homology relative local-to-global audit](https://github.com/eliottcassidy2000/math/commit/22c87460e9563ca19fe5d6751f88ad1d9bc931af): two genuine local witnesses must be compatible before global counts can be combined.
- [March small-order matching-cycle signed Pfaffian](https://github.com/eliottcassidy2000/math/commit/ecbc1e1bf0b1a9a0e7f5d4c46f9289951ade671d): preserve the actual matching mate when changing observation center. Here all mates of a named owner are forced onto one connector for every clean observer.
