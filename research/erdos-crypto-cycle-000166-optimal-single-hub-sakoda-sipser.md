# Cycle session 10/223 — 000166: optimal single-hub Sakoda–Sipser recurrence

Start 157, current 166, next 167. [Source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000166-sakoda-sipser-one-way-liveness). Read README, full relevant fixed-space lemmas and the doubling section including the row-major refinement. This strengthens the numerical exponent of the source's stated single-hub proof, not a claim to best known lower bounds in the literature or L≠NL.

The text uses five sources and five targets with a hub, choosing 2^(2/7) as a feasible base. Generalize to s sources U, t targets W, one hub z. Let L(h) be the universal minimum edge loss as defined in the paper, over linear covers and relevant lifts. The fixed-space intersection cost remains (s+t)L(h). Insert U×W in row-major order. For entry (i,j) (one-based), remove the hub, earlier rows, earlier columns of the current row. This deletes i+j−1 lanes, retains the new endpoints, and restricts all earlier added edges away. The same idempotent lifts, monotone fixed-space chain, and paper's restriction lemma apply literally, giving
  (s+t)L(h) ≥ Σ_(i=1)^s Σ_(j=1)^t L(h−i−j+1),   h≥s+t+1.
If r>1 satisfies Σ r^(−i−j+1)≥s+t, induction from h=2,…,s+t gives L(h)≥r^(h−s−t). The automaton-state conclusion follows with the original dimension-to-state factor of two.

## Sharp best single-hub rectangle and deletion ordering
Fix s,t and ANY ordering of the st different edges. At step e=(u,v), let C_e be a minimum vertex cover of the earlier edges that excludes both u and v: the deleted lanes besides the hub. Such a cover exists (delete all others). Let d_e=|C_e|. **For every integer k≥0, at most #{(i,j):0≤i<s,0≤j<t,i+j≤k} of the edges can have d_e≤k.** Row-major attains equality for every k: all i earlier sources and j earlier targets are forced by the retained endpoints, and they cover all earlier edges.

Proof, new finite interpolation argument. Label the sources by distinct rational x_i and targets by distinct y_j. For e=(u,v) use the polynomial
  p_e(X,Y)=∏_{i∈C_e∩U}(X−x_i) ∏_{j∈C_e∩W}(Y−y_j).
It vanishes at all earlier edges and is nonzero at e. Thus for any subset of the steps with degree d_e≤k, their evaluation vectors on the grid are independent by triangularity (ordered by insertion). The image of polynomials of total degree ≤k on the s×t grid has dimension precisely the stated monomial count: reduce modulo ∏(X−x_i), ∏(Y−y_j) without increasing total degree, then the rectangular monomial basis is independent by the two Vandermonde matrices. This proves the bound. It implies the weighted sum Σ r^(−d_e−1) is maximized by row-major for EVERY r>1 using cumulative counts, not just for the selected root. A partial set of edges cannot improve the objective, since any such order can be extended to include all remaining edges, preserving prior costs.

Now maximize the row-major ratio
  F_(s,t)(r)=r(1−r^(−s))(1−r^(−t))/((r−1)²(s+t)).
The optimum largest feasible base is at exactly s=t=6:
  r* is the unique >1 root of (1+r+…+r⁵)²=12r¹¹,
  r*=1.224898790434812…,
  log₂r*=0.292662548762553… > 2/7.
This optimum can be verified by a tiny exact integer calculation without numerical optimization. At rational r₀=1531/1250=1.2248, r₀/(r₀−1)²=24.2366…; hence s+t≥25 gives F<1. For smaller pairs compute the sign of
  a b (a^s−b^s)(a^t−b^t) − (s+t)(a−b)² a^(s+t),
where a=1531,b=1250. All 144 unordered pairs with s+t≤24 (s≤t, s≥1) are negative except (6,6), with positive integer 61430837005773417635369381037623230817898. Each F is strictly decreasing in r, proving all other pairs' roots are smaller than r₀, whereas the six-by-six root exceeds r₀. Also a^400 > 2^117 b^400 proves the rational certificate itself gives exponent >0.2925, without any floating-point logs.

Thus the stated source proof can be sharpened from Ω(2^(2h/7)) to **Ω(2^(0.2926625…h)) deterministic states**, with the same four-letter alphabet and no change to the linear cover argument. Exact integer checks establish the numerical inequality; no Lean rebuild performed. The cumulative-count lemma proves optimality among single-hub rectangular insertions using pure deletion of lanes, not arbitrary extensions of linear-cover machinery or other papers' methods.

## Archive cross-references
- [July centered grid footprint](https://github.com/eliottcassidy2000/math/commit/118dc00a30e09ef63f0669437831365b7a308357): polynomial grid nonvanishing becomes a rank cap on the number of cheap intermediate insertions.
- [March tournament hub deletion homology](https://github.com/eliottcassidy2000/math/commit/e680645eaada100ce918efb0fc939a9d66908832): deleting one marked vertex changes rank in a way not captured by tallying all vertices; here each marked edge has a precise deletion price.
- [June conflict-graph/Alcuin cover](https://github.com/eliottcassidy2000/math/commit/858a5a4356f3f5fed75514612ff710a3f4eaed4a): actual vertex-cover shape rather than raw conflict count determines legal transport, recovered here through an explicit polynomial separator.

Peer Weil's hierarchy of exact rectangular partitions and Hardy's rank-aware read constraints remind us that the named deletion set, not its average cardinality, is the price. The polynomial rank argument integrates all such sets into one triangular evaluation matrix; it also ties this actual proof optimization to the repository's matrix–staircase dictionary. No novel short-word separation or resolution of an open Erdős conjecture is claimed.
