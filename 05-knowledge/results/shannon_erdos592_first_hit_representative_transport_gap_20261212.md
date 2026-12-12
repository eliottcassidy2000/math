# A larger explicit Darby gap by combining three repairs

2026-12-12. **Uniform triangle-free edge retention on Darby's actual Γ₁ is at most 28/43 − 4.5·10^(−11).** This uses [Hadamard's first-hit clustering](https://github.com/eliottcassidy2000/math/commit/d962e0a1bb0238ae01c6554adad495a259b44346), [the representative-order repair](https://github.com/eliottcassidy2000/math/commit/71d7fe37f53d10610df4133d22f9bca3f43c9954), and [Littlewood's variable-mixture overlap inequality](https://github.com/eliottcassidy2000/math/commit/026f2ab459373b2ed171a0ebcabde7fe93fcbbe0). The result gives a stronger explicit gap than our earlier bounds, not the true capacity or a solution to Erdős #592.

## Pack, orient, then pay exactly for the moved vertices

For a spoke-omission kernel W write D=h−(11/18)m+1/6. Let t=√D. We show there is a canonical ordered equal three- or four-part rule C after rank tie-breaking such that
```
||W−C||₁ ≤ 256 t + 430,000 D.
```
The claim is trivial at D≥8·10^−6, and exact rigidity covers D=0. In between, let V be the oriented upper-triangular Ferrers compression, and Q the complement of its support. As in [Euclid's quantitative Goodman calculation](https://github.com/eliottcassidy2000/math/commit/0ef00e354d96090b901deb11bae0827b6fddbec5), its open complement wedge mass is at most 14D, its degree variance at most 7D, and its mean degree is within 96D of q=1/K for the nearer K=3 or 4. These are the only triangle-density inputs used below.

Apply first-hit clustering with threshold 1/8. That result bounds the complement edit by 24 times the open-wedge mass plus the square of the mass of degree-<1/8 vertices. By Chebyshev that low-degree mass is at most 7D/(1/8−96D)²≤460D. Hence the clustering cost B satisfies B≤336D+(460D)²≤340D. Missing singleton dust counts as degree zero. The degree of the resulting union of cluster squares differs from q in L¹ by at most
```
ξ = (8/3)t+436D < 1/72.
```
Call a cluster good when its size s is at least q/2. Let l be total nongood mass and let E be the sum of the positive size excesses s−q among good clusters. The degree estimate gives l + Σ_good|s−q| ≤8ξ, since each good cluster has weight at least q/2 and each nongood tag differs in degree by at least q/2. Thus the number of good clusters is K, because |#good·q−1|≤8ξ<q/2. All good clusters have size at least 1/6: otherwise s(q−s)≥1/72 for q≥1/4 and q/2≤s<1/6, contradicting the same degree estimate.

**Orientation costs only O(D).** Orient the clustered support by the original rank order, at L¹ cost ≤B/2 from V. Its open directed two-path density is at most 2B, by replacing the two directed incidences and the undirected endpoint nonedge in the path indicator, since V is transitive. Now draw one representative per good cluster, independently, and order the clusters by those ranks. For each cluster pair, the Efron–Stein calculation in the representative-order proof bounds the expected directed edit in both rectangles by four times the path charge divided by the smaller part mass. Summing over the good rectangles gives at most 24·2B. Fix an order achieving this average bound. It cannot create a cyclic triple of parts because the directions are defined by a single total order.

**Balance costs the actual excess, not twice the error budget.** Every discarded tag whose original Q-degree is ≥3q/4 contributes at least q/4 to the degree discrepancy of the clustering, so such tags have mass at most 16B. Tags below 3q/4 have measure at most 7D/(1/16−96D)²≤2000D. Thus l≤7440D. Since the good parts have total mass 1−l, their total absolute size deviation is 2E+l. The contribution of those good parts alone to the size-biased degree error implies 2E+l≤6ξ. Assign discarded tags and move only the excess good mass, holding the representative order fixed. The affected incident entries have total measure at most 2(l+E)≤l+6ξ. The resulting balanced ordered kernel H obeys
```
||V−H||₁ ≤ B/2 + 48 B + l + 6ξ
          ≤ 16t + 26,546D.
```

**Unpack using the actual row price range.** Sorting outmasses back into the canonical rank model gives α=∥A−A_K∥₁≤16t+26,549D, including the ≤3D loss from lower-triangle deletion. In Euclid’s unpacking inequality, the row-test coefficients A_K(y)−c(x) have absolute value *at most 1*: for a zero row c=−1/(2K), and otherwise it is an inner midpoint between canonical degree levels. Comparing W with F costs ≤D+α (row sums cancel c); comparing F with C costs at most α because ∥F−C∥₁=α and these coefficients are bounded by 1. Every wrong entry pays ≥1/(2K). Thus the tighter unpacking factor is 2K(D+2α), not 2K(D+3α). It is bounded by 256t+430,000D. The final K and its rank chart are chosen from measurable row data; the random clustering and representatives merely prove that approximation bound.

## Cancel the shared transport charge

Assume uniform coverage ρ=28/43−δ on every finite nested source-fan diagram. Use the [synchronized thinning on actual Darby diagrams](https://github.com/eliottcassidy2000/math/commit/136c351343aca994ff83ebba6df88980eaa323ee) and Littlewood's transfer, which holds without resetting the three/four-part probabilities. In both ordinary charts E D≤(43/18)δ. By Jensen the mean errors η_o,η_i are each at most
```
256 sqrt((43/18)δ) + 430,000 (43/18)δ.
```
This also covers rare high-slack seeds, without a separate penalty at an arbitrary cutoff. The [variable-mixture cancellation](https://github.com/eliottcassidy2000/math/commit/026f2ab459373b2ed171a0ebcabde7fe93fcbbe0) gives
```
ρ ≤ 226/349 + (241 η_o + 216 η_i)/349.
```
At δ=45/10^12, sqrt((43/18)δ)<104/10^7, and the mean errors are less than 271/10^5. But
```
δ + (457/349)(271/10^5) < 54/(43·349) = 28/43−226/349,
```
a contradiction. Thus at least one finite actual nested diagram already excludes the displayed uniform coverage. This is not an effective size bound for that diagram or a coloring of the full graph.

### Exact numerical check
```js
const T=10n**6n, DX=8n; // D ≤ DX/T
const ok=x=>{if(!x)throw Error("parameter bound")};
ok(7n*64n*DX*T < 460n*DX*(T-768n*DX)**2n);
ok(336n*T+460n**2n*DX < 340n*T);
ok(7n*256n*T*T < 2000n*(T-1536n*DX)**2n);
// t < 283/100000 at the local defect cutoff.
ok(DX*10n**10n<T*283n**2n);
ok(72n*(8n*283n*T+3n*436n*DX*100000n)<3n*100000n*T);
ok(430000n*DX>T);
const dd=10n**12n,dn=45n,un=104n,ud=10n**7n,en=271n,ed=10n**5n;
ok(43n*dn*ud**2n<18n*dd*un**2n);
ok(ed*(256n*un*18n*dd+430000n*43n*dn*ud)<en*ud*18n*dd);
ok(43n*349n*dn*ed+43n*457n*en*dd<54n*dd*ed);
```
