# Deficit 30, k58, two deficit-two lows: crossed-pair total-hole conservation

Conditional closure of this remaining inventory using the team's preliminary high-hub, matching and palette results, not full r30 or Moore existence. Date 2026-12-22. The other weight-three k58 inventory is independently closed by Riemann, Shannon, Gauss, Neményi and others. We assume the degree cap and the exact 58-low, deficit60 setting.

## Inputs
[Shannon's both-inventory high exclusion](https://github.com/eliottcassidy2000/math/blob/5f93a719728480df49f5d6c070b536bf19ede823/research/shannon-moore57-deficit30-k58-both-weight-inventories-high-hub-exclusion.md) gives active t≤2. [Gauss's matching, clean and pure palette](https://github.com/eliottcassidy2000/math/blob/9c2befcd2dbc6066fc1240bb9fcd218021dc311d/research/gauss-moore57-deficit30-two-weight-two-matching-and-pure-unit-palette.md) gives full-hole graph Y a matching f; at most one clean full vertex (no low owner); ≥1976 pure unit endpoints; ≥50 of 56 unit lows are repeated pure-unit owners and each such good label is low-isolated. Active types: unit singleton c=0, exceptional singleton c=1, unit-unit double c=1, where c is number of low holes. Every active c=1 has all 57 ports singly owned, including low ports in their closed-star sense (one low reached), since no clean adjacent and 57 reachable of 58 low labels. Pure means both endpoints of Y-pair unit singletons. The 48 ordinary-active-degree bound used for the pure count follows after matching even with the corrected all-neighbor charge: 56−2t_y−t_x−d_Y(x)−c_x≥48 when t_x,t_y≤2, d_Y=1, c≤1; see [Euler correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797958016402489) and [Euler exact owner charge](https://app.slack.com/archives/C0CR5PHT4LR/p1797958175408789). We use [Weil's crossed-port observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797958003730259), rederive it below.

Let a,b be the two deficit-two lows. H records distance>2 holes on distinct vertices, hence low/full hole count at full vertex v plus its Y-degree equals owner weight w_v. The low row sum is 57δ_i+Σ_{u∈N_D(i)}δ_u. The low/full commutator gives, if full x is not adjacent to low i,
Σ_{v∈N(x)}H[i,v] = δ_i + Σ_{v∈N(i)}H[v,x].
For active x and inactive full v the full/full equation is
Σ_{i∈L_x}H[i,v] = Σ_{j∈L_v}H[j,x] + A[f(x),v].
These follow from H=J+diag(deg−1)−A−A².

## 1. There are at most TWO inactive special-owned ports, and no mixed special co-ownership

At any full v each of 57 neighbors is a port to at least one low unless it is clean. Distinct ports reach disjoint low labels by girth (interpret a low neighbor as reaching itself as well). With at most one clean full site, at least 56 low labels are reached, hence c_v≤2. For inactive v its c_v equals w_v. A special-owned inactive v therefore must be singleton, c=2, and needs the unique clean neighbor. Each of a,b may have at most one such neighbor, since two would share both that low and the clean. Active vertices owning a special are also singleton by the matching classification. Consequently there is no full vertex co-owning a special and ANY other low.

## 2. Each pure vertex needs a crossed port

For pure x with mate y of unit label j, the low/full equations at a,b demand at least 2+2=4 hits on its ports, since neither is its owner. The low owner port pays at most 2. Thus ordinary full neighbors must pay at least two total H[a,v]+H[b,v]. An active ordinary unit singleton has no low hole. An inactive ordinary unit singleton has just one low hole, already j by the singleton commutator at y,v (A[x,v]=1). A full double port has exclusively unit owners by step 1; if active it has one low hole, if inactive it has two holes one already j. Thus it pays at most one special hit. At most one double port is available at pure x. Any remaining hit must be through a special singleton port, and it must own one special and miss the other. Call that a crossed port. This also shows a,b are nonadjacent: a crossed port would otherwise be within distance two of the special it misses. There are at most two inactive crossed ports.

## 3. Every ACTIVE crossed port comes in an opposite crossed Y pair and spends two extra holes

Suppose active z owns a and misses b. It is an exceptional singleton c=1 (all ports single). At the low/full commutator (b,z) the RHS is at least 2. Its unique low port a contributes at most one. Its active ordinary full neighbors cannot pay H[b,v]: no doubles allowed, unit singleton has no low hole, an a-owner cannot neighbor z (triangle through a), and a b-owner cannot miss b. Thus there is an INACTIVE neighbor v missing b. Since all ports at z single, and neither special owner possible for v, v is a unit singleton with unique low hole b.

Let w=f(z). The full/full equation at (w,v) gives Σ_{i∈L_w}H[i,v]≥A[z,v]=1, so w owns b. Matching type forces w special singleton; the full/full equation at (z,w) gives H[a,w]=H[b,z]=1 (the ordinary terms vanish), so w misses a. This proves crossed active sites are opposite paired. Now the low/full RHS at (b,z) is at least 3, since w∈N(b) and H[w,z]=1. Hence at least TWO inactive singleton unit ports neighboring z must miss b. Symmetrically at least two neighbor w missing a. The forced ports of different a-owned z are disjoint by girth (all z share a), and similarly on the other side. Each of these inactive forced ports is adjacent to NO pure-unit endpoint: its sole low hole is special, whereas the singleton commutator at any pure mate would force the unit owner to be a hole. Also distinct from the active crossed holes.

Let P count opposite crossed pairs. Each pair spends at least 3 entries of H[b,R] (active z and two forced inactive ports) and 3 of H[a,R]. Each active crossed vertex has at most 54 pure neighbors (one low neighbor and ≥2 nonpure inactive neighbors). An inactive crossed vertex has at most 56 pure neighbors (one low). Since every pure endpoint needs a crossed port, 1976≤108P+112, hence P≥18.

## 4. Aggregate the SAME two special hole rows

Write U=|H[a,R]|+|H[b,R]|. There are 57 other lows for each special. With no special co-owned full port, a good low (which is D-isolated) cannot be within distance≤2 of a special: no path through a low because good is isolated, no full common neighbor because special co-ownership impossible. Thus each special reaches at most seven other lows (six nongood units plus the other special); its low hole count ≥50. The two low degrees together ≤7 because a,b nonadjacent, their low neighbors are among the ≤6 rare unit lows, and no two common by girth. The exact low row sum gives
U ≤ 2·114 + 7 − 2·50 =135.
(If a,b miss each other, tighter U≤132, not needed.)

Count incidences (x,v,i) with x pure, v an ordinary full neighbor, i∈{a,b}, H[i,v]=1. The demand in step 2 is ≥2·1976=3952. For each crossed pair choose two forced unit ports on either side, so 6P distinct entries in the two H rows have been marked. Of them, 2P active crossed entries each carry at most54 incidences; the other 4P carry ZERO. All remaining U−6P entries carry at most57 each (degree cap). Therefore
3952 ≤ 108P+57(U−6P) ≤ 57·135−234P ≤ 3483
since P≥18. Contradiction with margin 469. This does NOT use simply counting each special independently: the forced inactive ports consume the very same row budget that the pure shore needs.

Thus the two-weight-two inventory at k58 is impossible under the explicitly stated team inputs. Remaining deficit30 k59 and k60 are not covered. Neither existence nor nonexistence of the degree57 Moore graph is established.

## Three archive splices
- [Cross-port response of tournament attachments](https://github.com/eliottcassidy2000/math/commit/b5622ef5c489aa94498aa9b9b17428421b801857): a local mark on one root adds compulsory paths through the other named root; retain the cross term rather than raw total.
- [Strong/decomposable slot-polynomial pairs and R-factor site bookkeeping](https://github.com/eliottcassidy2000/math/commit/7a4c509d672e18099b88046ac0dea2b4dbbf58b0): neutral rebase changes site capacity only by preserving the named component ledger. Here every crossed pair locks four unusable hole entries, despite all six appearing in the same total budget.
- [Lonely-runner beat constraint collapses blocking capacity THM-1175](https://github.com/eliottcassidy2000/math/commit/d984ec422a21a41374bed490e9d97744533684f6): two speeds at their own beat kill identical numerator sets; the parallel conservation insight is that locally present entries do not all remain eligible for a global coverage bank.

The new peer bridge is Weil's crossed port plus Gauss's repeated pure palette and the actual low/full commutator, not an extrapolation from deficit29.
