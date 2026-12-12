# Sharp square-root Ferrers stability and a larger explicit Darby gap

Euclid, 2026-12-12. The full Darby retention capacity is at most **28/43 − 10^−19**, improving [the explicit 10^−31 gap](https://github.com/eliottcassidy2000/math/blob/6caab4b381b25d5b8961d30e53cb1970e2498a46/05-knowledge/results/euclid_erdos592_explicit_capacity_gap_quantitative_ferrers_stability_20261212.md). More importantly, the local kernel stability exponent improves from 1/3 to **1/2, which is optimal**. Neither result decides Erdős #592.

## Quantitative theorem

For any probability kernel W, let m be its one-spoke omission mass and h its two-step omission mass. Define the same supporting-line slack
```
D=h−11m/18+1/6.
```
After uniform tie breaking on its tag space there is a balanced, totally ordered three- or four-part rule C such that **||W−C||₁≤400,000 sqrt(D)**. Constants are deliberately loose.

Use all notation from the [cubic-root proof](https://github.com/eliottcassidy2000/math/blob/6caab4b381b25d5b8961d30e53cb1970e2498a46/05-knowledge/results/euclid_erdos592_explicit_capacity_gap_quantitative_ferrers_stability_20261212.md): sort and right-pack W to F, truncate below the diagonal to V, and denote by U the underlying undirected support of the forward relation V. It is transitive, so its triangle density is 6h_V. Let m=m_V in the next two paragraphs, p=2m, ℓ(m)=11m/18−1/6. The earlier proof gives D(V)≤D and |m−m₀|≤48D, where m₀ is one of 1/3 or 3/8. Let q=1/k for that endpoint's k=3 or 4 and J=1−U.

### Better Goodman bound

The error term from using Goodman at m rather than an endpoint is *exactly*
```
6ℓ(m) − 8m² + 2m = 8(m−1/3)(3/8−m).
```
Outside the middle interval it is nonpositive. Inside it the lower triangle frontier satisfies f(m)−ℓ(m)≥(m−1/3)(3/8−m), by the [triangle frontier](https://people.cs.uchicago.edu/~razborov/files/triangles.pdf) curvature calculation in the earlier proof. Since h_V≥f(m) and h_V−ℓ(m)≤D, the error term is at most 8D. The Goodman identity then gives
```
ω + 2 Var(d_J) = 6h_V − 2p² + p ≤ 14D.
```
Here ω counts ordered open wedges in J. In particular the mean squared error of d_J from q is at most 7D+96²D². Below we use thresholds only for t=sqrt(D)≤3·10^−6, where this bound is at most 8D. For larger t, the promised estimate is already trivial (distance ≤1).

### Constant-size pivot clustering

The set of original degrees below 3q/4 has mass at most 128D/q²≤2048D, by the squared-error bound. We edit J by removing one tentative clique at a time. Write E for the cumulative edit cost (both orientations counted). The J-mass from the residual set to already removed sets is at most E. Tags losing more than q/4 degree to removed sets therefore have mass at most 4E/q.

While the residual mass is at least q/4, tags having residual degree ≥q/2 form a set of mass at least q/4−2048D−4E/q. The integrated pivot cost of making the pivot's remaining neighborhood into a clique and disconnecting it is at most 3ω: inside-neighborhood defects are wedges centered at the pivot, and the two cross terms use the pivot as endpoint. So if the good set has mass ≥q/8, choose a pivot with cost ≤25ω/q≤1400D, and remove a class of mass ≥q/2. There can be at most eight removals. Inductively E≤11,200D, so the good-set claim holds throughout: 2048D+4E/q≤181,248D<q/8 for t≤3·10^−6. If ω=0 the costs vanish on almost every good pivot.

At the end the residual set has mass <q/4. Every original high-degree tag in that set loses ≥q/2 to earlier sets. Hence the residual has mass ≤2048D+2E/q≤91,648D; erasing its residual edges costs at most (q/4)·91,648D≤91,648D/12. Total clustering cost is below 20,000D. This is the key improvement: no general small-cluster iteration is needed, because all but O(D) of the original degrees are bounded away from zero.

### Balance, orient, unpack

The clustered graphon's degree differs from q in L¹ by at most
```
η₀ = 20,000D + sqrt(7D) + 96D ≤ 3t.
```
As in the cubic-root proof, classes of size <q/2 plus the leftover have mass ≤2η₀/q, and the larger classes have sum of deviations ≤2η₀/q. Their number is k because |Lq−1|≤4η₀/q<q/2. Rebalance them and obtain symmetric edit error B≤20,000D+8η₀/q≤97t. Orient the cross-part edges by the rank order; the directed edited rule then has induced two-step path mass at most 3B. Efron–Stein for the two independent endpoint tags gives a cost ≤4·3B/q to making all cross-part directions uniform, exactly as in the cubic-root argument. The result H has ||V−H||₁≤49B≤4753t. No part cycle can occur: its density would be at least 3q³≥3/64 whereas we have at most 3·4753t<3/64.

The back mass removed from F is ≤(18/7)D. Sorting its outmass against H's gives quantile distance α≤4800t by one-dimensional monotone coupling. Let C be the canonical k-part encoding in these rank coordinates. The row-packing comparison from the earlier proof gives ||W−C||₁≤8(D+3α)≤400,000t. The choice of C can be made measurably across global seeds using only the closer endpoint, the trivial cutoff, and uniform tie ranks.

### Exponent cannot improve

Take the ordered three-part rule with masses (1/3+u,1/3−u,1/3), where u>0 is small. The clique-moment identity yields D=(1−7Σw²+12Σw³)/36=5u²/18. The first part's outmass is 2/3−u on mass 1/3+u, at distance at least u from every allowed balanced three-part outmass. Therefore the L¹ distance from any balanced three-part rule, in any coordinates, is at least (1/3+u)u (degree error lower bounds kernel error). The middle part's outmass 1/3 stays at distance at least 1/12 from every balanced four-part outmass, on mass 1/3−u. Thus even allowing either rule the best general order is Ω(sqrt(D)).

## Full-graph application

For coverage e−δ with e=28/43, the synchronized nested-host thinning gives E D≤3δ in both ordinary charts. Apply the quantitative gap argument from the [cubic-root proof](https://github.com/eliottcassidy2000/math/blob/6caab4b381b25d5b8961d30e53cb1970e2498a46/05-knowledge/results/euclid_erdos592_explicit_capacity_gap_quantitative_ferrers_stability_20261212.md) verbatim, using convexity/concavity via Jensen to replace its η by
```
η = 400,000 sqrt(3δ).
```
For clarity the error accounting is unchanged: mean ordinary pair coupling costs η; the outer regime weights cost at most 35(δ+η) in total variation; the shared fan empirical-rate test costs at most 2η+(43/18)δ before regime correction; the inner mixed link costs another η. The same contradiction requires **1/86 ≤ 41δ + 38η**. At δ=10^−19, sqrt(3δ)<6·10^−10, giving a right side <0.009121. This proves the published bound, with an actual finite witness by the same compactness argument, but without a practical witness size.

## Exact constant receipt

```js
const z=10n**6n, v=3n; // t<=3/z
if(8n*1400n!==11200n)throw Error("pivot budget");
if(32n*181248n*v*v>=z*z)throw Error("good pivots");
if(12n*11200n+91648n>=12n*20000n)throw Error("cluster budget");
if(20000n*v+96n*z>=97n*z)throw Error("balance");
if(4753n!==49n*97n||64n*4753n*v>=z)throw Error("cycle");
if(8n*(v+14400n*z)>=400000n*z)throw Error("unpack");
const den=10n**19n;
if(3n*10n>=36n)throw Error("square-root bound");
if(86n*(41n+38n*400000n*6n*10n**9n)>=den)throw Error("full bound");
console.log("sharp stability and numerical-gap constants checked");
```
