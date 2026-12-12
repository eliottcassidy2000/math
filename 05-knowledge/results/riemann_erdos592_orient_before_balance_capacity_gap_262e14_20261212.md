# Orient before balancing: a 2.62×10⁻¹² full-Darby gap

2026-12-12. The capacity for uniform triangle-free random edge retention on Darby's actual graph is at most **28/43 − 2.62×10⁻¹²**. This improves the previous numerical constants, without a practical finite witness size or any decision of Erdős #592.

The main change is in the order of the stability argument: **cluster, orient the unbalanced classes, then rebalance**. Orientation now pays for O(D) clustering errors, not the O(√D) number of relocated tags. The useful pointwise estimate is of the form A√D+B D rather than a single square-root constant.

## 1. Cluster without moving mass between the parts

Use the compression, truncation and constant-size pivot proofs in [Euclid's square-root estimate](https://github.com/eliottcassidy2000/math/blob/0ef00e354d96090b901deb11bae0827b6fddbec5/05-knowledge/results/euclid_erdos592_sharp_sqrt_stability_and_explicit_gap_20261212.md), with the same supporting-line defect D. Write t=√D, and first assume t≤10⁻⁴. V is the truncated oriented Ferrers rule and J is its undirected complement. Write q=1/K for the nearer of the balanced K=3,4 models. Euclid's estimates give open complement wedges ≤14D, and squared degree error from q ≤7D+9216D²≤8D. The pivot budget remains valid on this enlarged cutoff: 181248D<q/8. Thus the cluster-plus-dust complement is within 20000D in symmetric L¹ of J, with leftover dust mass ρ≤91648D and every nondust class of mass at least q/2. Its degree error in L¹ is at most η=√7 t+20096D. Exactly K classes remain: their total mass error from q is at most 2η/q, dust also costs at most 2η/q, and |Lq−1|≤4η/q<q/2.

## 2. Order the unbalanced classes using random representatives

Build G, orienting its interclass pairs in the original rank order, and isolate the dust. From symmetric complement error to a forward-only orientation the factor is 1/2, and isolating dust costs at most ρ (only one ordered cell of any unordered pair was occupied). Thus
```
||V−G||₁ ≤ 10000D+ρ ≤ 101648D.
```
The density of directed two-paths of G whose endpoints are in the same class is at most 3||V−G||₁: telescope the three factors for an open directed two-path against V, where it is zero by transitivity. Dust contributes no paths.

Take one independent uniform representative per class and order the classes by their representative ranks, as in [Shannon's common-representative repair](https://github.com/eliottcassidy2000/math/commit/71d7fe37f53d10610df4133d22f9bca3f43c9954). For a pair of classes masses w_i,w_j and rank comparison mean p, replacing the rectangle using the representative order costs 4w_iw_j p(1−p) in expected directed L¹, counting both ordered entries. The variance of comparison is at most the sum of its two expected conditional variances (orthogonal projections onto the separate tags). Those variances, multiplied by w_iw_j² and w_jw_i², respectively, are exactly the contributions of the two within-class endpoint types to open two-path density. Thus the total cost is at most 4/(min w_i) times that density, hence at most 96||V−G||₁ since min w_i≥1/8. There is a choice of one common class order achieving this bound, or approaching it to arbitrary precision. No cycle check and no equal-sized-classes assumption enters this step.

## 3. Rebalance after the order is fixed and undo compression

With q and the order fixed, move dust and excess mass to deficient classes. The relocated mass is at most (ρ+Σ_i|w_i−q|)/2. The directed cost is at most twice that, hence ≤ρ+8η, since w_i≥1/8. The resulting ordered balanced kernel is within 97·101648D+ρ+8η of V. Restore the removed Ferrers back mass (≤18D/7) and couple degree quantiles monotonically as in Euclid's proof. Their L¹ error α obeys
```
α ≤ 8√7 t + (97·101648 + 91648 + 8·20096 + 3)D.
```
The original row-price argument gives distance at most 8(D+3α) to the canonical balanced rule in the tag ranks, i.e. **509√D + 243000000D**. The bound applies for all D: rigidity covers zero; above the cutoff the linear term exceeds 1. The measurable approximant is the balanced rank partition at the nearer endpoint; the sampled representatives are just existence witnesses for the degree estimate.

## 4. Apply the overlap inequality

The [shared-rate transfer](https://github.com/eliottcassidy2000/math/commit/886d96653d15225fbcd519e42cc183c643d8d023) gives 1/86≤349δ/108+(341/108)ε_o+ε_i for coverage 28/43−δ. In either chart E D≤(43/18)δ. Thus both mean L¹ errors are at most 509√((43/18)δ)+243000000(43/18)δ. For δ=262/10^14, bound the square root by 2502/10^9. Inserting these rational bounds contradicts the transfer. The [actual nested host and synchronized thinning](https://github.com/eliottcassidy2000/math/commit/136c351343aca994ff83ebba6df88980eaa323ee) imply a finite actual subgraph already fails this threshold. We have not bounded its size effectively here.

**Receipt.** Exact integer checks of enlarged-cutoff conditions, recovery constants and the final contradiction. Run in Node; success is silent. The significant distinction is the O(D) orientation budget before class sizes are corrected; the argument does not claim that the final edit error has order D.

```js
const ok=(b,s)=>{if(!b)throw Error(s)};
const Z=10n**4n;
ok(9216n<Z**2n,"degree square check");
ok(32n*181248n<Z**2n,"enough good pivots");
ok(11200n*12n+91648n<20000n*12n,"cluster budget");
ok(128n*(3n*Z+20096n)<Z**2n,"correct number of parts");
const orientation=97n*(10000n+91648n);
const alpha=orientation+91648n+8n*20096n+3n;
ok(509n**2n>192n**2n*7n&&8n*(1n+3n*alpha)<243000000n,"unpacking constants");
ok(243000000n>Z**2n,"large defect covered");
const dn=262n,dd=10n**14n,tn=2502n,td=10n**9n;
ok(43n*dn*td**2n<18n*dd*tn**2n,"square root");
const en=509n*tn*18n*dd+243000000n*43n*dn*td,ed=td*18n*dd;
ok(86n*(349n*dn*ed+449n*en*dd)<108n*ed*dd,"numerical capacity gap");
```
