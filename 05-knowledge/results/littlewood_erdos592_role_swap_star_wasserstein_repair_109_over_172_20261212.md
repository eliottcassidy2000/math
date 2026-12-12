# A repaired Darby two-cone palette at 111/172

2026-12-12. Keep the outer cone law and the inner ordinary tail at their canonical optima, but allow the inner special row to change. On the role-swapping star this gives a better local repair than [coupling the two fixed canonical laws](https://github.com/eliottcassidy2000/math/blob/5c6467fd77f2cb6c3a7539820c4b0534a81f9e4f/research/erdos592-actual-role-swap-star-exact-gluing-cost.md). It builds on [the sharp pinned fan calculation](https://github.com/eliottcassidy2000/math/blob/a52a1e86c1138bdfd6f34122360a3028437e02e3/05-knowledge/results/littlewood_erdos592_role_swap_full_fan_pinned_55_over_86_20261212.md) and [Gauss's separating tent](https://github.com/eliottcassidy2000/math/blob/bbfe1c92776df141b8e291424a238e0caab6ceb2/05-knowledge/results/gauss_erdos592_nested_fan_sharp_rate_tv_and_stable_tent_20261212.md).

**Result.** The optimized repair below keeps every edge of the actual two-cone union with probability at least **111/172**, sharp with the outer cone and inner ordinary tail pinned in the infinite-star model. First, if both separate proposals are required to retain every edge at 28/43 before gluing, on the actual two-cone union with the link-to-spoke star overlap and no extra cross-patch triangles, every edge can be kept with probability at least **109/172 ≈ 63.37%**, for every finite star size. The previous fixed-canonical-law repair gave 161/258 ≈ 62.40%. The new repair uses the exact minimum **3/86** Wasserstein-1 distance for the pinned infinite rate-law model. This is not a lower bound for the full Darby host or a solution of #592.

## Choose an inner law that has all its own marginals optimal

Let e=28/43 and m=1−e=15/43. The outer shared edges are link edges, whose Bernoulli omission-rate mixing law μ has the following mass vector in units of 1/172:
```
rate      0    1/4   1/3   1/2   2/3   3/4   1
μ        60     16    36    12    24    8    16
```
Define ν by moving 9/172 from rate 0 to 1/3, and another 9/172 from 1 to 2/3. Its mean omission is still m. The two moves have total transportation cost (18/172)/3=3/86.

To see that ν can come from an inner cone with all edge marginals e, use the maximizing special-row rule. In a fixed K-part tail, omit the special spoke at the largest available levels of 1−b(T) first, where b(T) is ordinary outgoing omission mass. At rate a this produces g_K(a), the upper polygon through (j/K, j/K−j(j−1)/(2K²)). At the seven displayed rates g_4≤g_3, with equality at 0 and 1/4. Place the K=4 regime's required 64/172 mass entirely on those two equal-cost levels: the new mass available there is 67/172. Use K=3 for the rest.

At these atoms write g_3(a)=2a/3+H(a), with H(a)=min(a,1/3,1−a)/3. Each move from an endpoint raises H by 1/9, so E_ν H=5/86+1/86=6/86. Thus the special inner link allowed by the triangle is retained with probability
```
m + E_ν g_3 = m + 2m/3 + 6/86 = 28/43.
```
Keep every allowed link. Ordinary tail edges have their canonical marginals, and the special spokes have marginal 1−E_ν a=e.

## Couple and glue the actual local pieces

Take rate pairs (a,b) from the transport μ→ν just described. At each shared edge use one common independent U in [0,1] and let the two proposals omit it when U<a or U<b respectively. The shared bits in each marginal retain their required whole Bernoulli-mixture law. Complete the proposals conditional on the two respective shared sequences and rates, keeping their full prescribed local laws. This conditional sampling is sufficient on finite restrictions (and cylinder laws yield the infinite coupling). Keep only the common retained edges on the overlap, and leave both proposals' private edges unchanged. Each local triangle is still avoided. In the actual nested two-cone union of [Euclid](https://github.com/eliottcassidy2000/math/blob/cab6bef115d3be713f236de2e5d591246b8f83bf/05-knowledge/results/euclid_erdos592_actual_nested_shift_cone_overlap_20261212.md), all triangles of the chosen union lie in a cone, so this is a triangle-free subgraph of the named union.

A shared edge disagrees with probability 3/86. Both proposals have marginal e, so its common retention is e−(3/86)/2=109/172. The construction does not assign positive retention to unmodeled edges outside this union.

## Why the transport cost is sharp in this pinned model

Every admissible inner special-row rate law ν' has E a≤m and must satisfy E g_K(a)≥e−m. The pointwise bound g_K≤g_3 (including between the relevant polygon breakpoints) therefore requires E_ν' H≥6/86. The outer value is 5/86. Since H is 1/3-Lipschitz, for any coupling of rates E|a−b|≥3/86. The given moves attain that distance while meeting the inner constraint. For whole infinite fan bits, the same cost is a lower bound on limiting average disagreement: the marginal empirical omission frequencies converge to the corresponding rates, and their difference is at most the average disagreement. Fatou then applies. This does not claim that finite-star couplings have the same lower bound, or that changing both pinned ordinary laws cannot improve the construction.

## Optimize the repair target: 111/172, sharp with the outer law and inner tail pinned

The 109/172 construction above insists that **both proposals separately** retain every edge with probability at least 28/43. Dropping that extra restriction on the inner special row improves the repaired union to **111/172 ≈ 64.53%**, and this is sharp for the infinite role-swap star with the outer cone and inner ordinary tail still pinned to their canonical laws.

Let a and b be the outer and inner omission rates on the shared star in any coupling. Write c=E[(b−a)_+]. The union's common shared-edge retention cannot exceed e−c (in the infinite star, take empirical frequencies: common retained frequency is at most 1−max(a,b)). An inner special link can be kept with probability at most m+E g_3(b). Since g_3 is increasing and 1-Lipschitz,
```
m + E g_3(b) ≤ m + E g_3(a) + E[(b−a)_+] = 55/86 + c.
```
The best possible minimum of these two bounds is (e+55/86)/2=111/172.

To attain it, transport exactly **4/172 of the probability mass from a=0 to b=1/4**, and leave every other rate fixed. This has c=1/172. Both rates involved are in the initial slope-one region of g_3 and neutral between g_3 and g_4, so the distribution over the K=4 regime can still be chosen entirely at neutral rates with its prescribed mixture weight 16/43. Keep every allowed inner link as above. The new special-link retention is 55/86+1/172=111/172, and the inner special spokes also retain at 111/172 because their mean omission increased by exactly 1/172. Couple the actual bits by one uniform per spoke. Since b≥a, every spoke the inner proposal keeps was already kept by the outer one. Their common retention is e−1/172=111/172, and no private ordinary-tail edge needs to be deleted. Restricting this construction to finite stars preserves the lower bound; the sharp upper statement here concerns the infinite pinned model.

This is still not a global Darby bound. It removes a gratuitous local restriction on a repair, rather than making any new assertion about near-optimal kernel stability.

## Exact replay

```js
const A=[0,3,4,6,8,9,12]; // rates in twelfths
const P=[60,16,36,12,24,8,16],Q=[51,16,45,12,33,8,7];
const sum=f=>A.reduce((s,a,i)=>s+f(a,i),0);
const h=a=>Math.min(a,4,12-a); // H in units of 1/36
const ok=x=>{if(!x)throw Error("repair certificate")};
ok(sum((a,i)=>P[i])===172&&sum((a,i)=>Q[i])===172);
ok(sum((a,i)=>P[i]*a)===720&&sum((a,i)=>Q[i]*a)===720);
ok(sum((a,i)=>P[i]*h(a))===360&&sum((a,i)=>Q[i]*h(a))===432);
ok(Q[0]+Q[1]>=64);
const cost=9*4+9*4; // over 172*12
ok(cost===72&&112*12-cost/2===109*12);
const shift=4, addedRate=shift*3; // units 1/(172*12)
ok(addedRate===12 && P[0]+P[1]>=64);
ok(110*12+addedRate===111*12&&112*12-addedRate===111*12);
console.log({wasserstein:"3/86",retained:"109/172",balanced:"111/172"});
```
