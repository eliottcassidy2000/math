# Role-weighted path edits give a 3.6·10^-11 Darby capacity gap

**Strongest same-session bound: 28/43 minus 3.6·10^-11.** The first argument gives 3·10^-15. Its first-hit and signed-surplus refinement gives 3·10^-12 with the original tent transfer. The final section preserves the sharp leading balance coefficient, and uses Littlewood's mixture-preserving transport cancellation, to improve Hadamard's 1.5·10^-11. No effective witness size or resolution of #592 follows.

**Strongest same-session bound: 28/43 minus 3·10^-12.** The first argument here gives 3·10^-15. Combining its role-weighted path bound with [Hadamard's exact first-hit clustering](https://github.com/eliottcassidy2000/math/blob/d962e0a1bb0238ae01c6554adad495a259b44346/05-knowledge/results/hadamard_erdos592_first_hit_cluster_capacity_20261212.md) and balancing by the actual signed surplus gives the stronger bound in the addendum. No effective witness size or resolution of #592 follows.

2026-12-12. Combine [Euler's variance repair](https://github.com/eliottcassidy2000/math/commit/7d9ba4a62a321d32416dfd2131e81c3ed2b07124), [Shannon's representative order](https://github.com/eliottcassidy2000/math/commit/71d7fe37f53d10610df4133d22f9bca3f43c9954), and [Gauss's scalar stability and nested tent](https://github.com/eliottcassidy2000/math/commit/9737ac6090c16840356ccbd9db2a9856729d000d). The full Darby upper bound is
```
28/43 - 3·10^-15.
```
This improves the posted 10^-17 gaps. The gain is to orient **before** rebalancing and charge the precise roles of inserted steps and removed shortcuts, rather than charge every edited edge as if it could sit anywhere in the test. No effective witness size, finite palette, or resolution of Erdős #592 follows.

## The within-class path budget

Write s for ordinary kernel defect and eta=sqrt(s). Take 0<eta<=0.00011. Use Euler's optimized random-anchor schedule with Gauss's wedge bound 18s to obtain the clustered symmetric support within Delta<=2 sqrt(54) eta+54 eta²<=14.71 eta of the transitive Ferrers support. The degree integral of that clustered model against the nearest balanced part size q=1/K, K in {3,4}, has error
```
xi <= Delta + 3 eta + 72 eta² <= 17.72 eta.
```
As in the cited degree count there are exactly K substantial classes (size at least q/2): deviation in their count is at most 4K² xi<1. Their individual size error from q is at most 8 xi, so all are between 0.23 and 0.35. Let G be the clustered board oriented by the original rank, without balancing. Its directed L¹ cost versus the transitive Ferrers board V is at most Delta/2. Write e_plus and e_minus for its directed insertion and deletion masses. Thus e_plus+e_minus<=Delta/2.

Let P be the mass of directed G paths x→y→z whose endpoints are in the same substantial class and whose middle is in another substantial class. If either step is inserted, fixing that step fixes the class of the other endpoint, costing at most 0.35 per inserted step. If neither step is inserted, both are present in V and its transitivity forces the shortcut x→z in V. That shortcut was deleted in G. Once fixed, its possible middle labels lie outside the endpoint class, of mass at most 0.77. Consequently
```
P <= 0.70 e_plus + 0.77 e_minus <= 0.77 Delta/2.
```
The bound only charges the two possibilities that can cause a path without its shortcut. Insertions on an unrelated pair or deletions of a surviving step do not pay.

## One representative order, then balance

Sample one representative per substantial class and use their common rank order to orient every such class pair. In the normalized I-by-J rectangle let Z be the original comparison of independent labels, with mean p. A fresh pair of representatives disagrees with it with probability 2p(1-p). The two independent-coordinate conditional variances pay at least Var(Z), by the orthogonal row/column decomposition. Upon rescaling, they are precisely the directed path masses with both endpoints in one class and the middle in the other. Counting both affected entries on a flip, the total expected directed edit is at most (4/0.23)P. A representative realization attains at most this edit, and its class order is transitive automatically.

Discarded mass plus surplus mass of the substantial classes is at most 8 xi: each discarded label pays degree deviation at least q/2>=1/8, and a surplus class pays at least its surplus times its size, also at least 1/8. Assign the discarded mass and move precisely the surplus to fill deficits. This affects only pairs incident to those labels and adds L¹ cost at most 16 xi. Thus before sorting back to the original rank chart a balanced ordered model differs from V by at most
```
Delta/2 + (4/0.23)(0.77 Delta/2) + 16 xi <= 390 eta.
```
Restoring the Ferrers-deleted mass adds at most 18s/7 to the sorted-degree deviation. Gauss's row-price recovery bounds the final original-kernel edit by
```
8 [s + 3(390 eta + 18s/7)] <= 9400 sqrt(s).
```
This bound also holds for eta>0.00011 by the trivial distance cap one, and at s=0 by exact rigidity. There is no rare-seed threshold to insert at the final stage.

## Feed the existing nested tent

At alleged full-graph coverage e-delta, e=28/43, the same actual-host nested extraction bounds the mean ordinary defect by (43/18)delta. Hence the expected canonical edit epsilon is at most 9400 sqrt((43/18)delta). The same tent test demands 1/86<=(41/3)delta+13 epsilon. For delta=3·10^-15 the edit is smaller than 1/1250 and the demanded inequality fails. The averaging and arbitrary dependence of the special label are unchanged.

Exact parameter receipt:
```js
const D=10n**15n,G=3n,C=9400n,A=1250n;
if(C*C*43n*G*A*A>=18n*D || 86n*(41n*G*A+39n*D)>=3n*D*A)
  throw Error("no numerical contradiction");
```
This checks the final margins, not the graph proof. The role distinction is also falsifiable: omitting the shortcut term would give P=0 for any deletion-only edit, disproved by deleting only x→z from an oriented triangle while keeping x→y→z.

Archive cues: [metagraph shortcut census](https://github.com/eliottcassidy2000/math/commit/00263c60), [signed Gilbreath endpoint shortcuts](https://github.com/eliottcassidy2000/math/commit/db8456dd), and [within-class tiling order](https://github.com/eliottcassidy2000/math/commit/3156c006).


## Addendum: first-hit clustering and signed-surplus balancing

Take eta=sqrt(s)<=0.001. Use Hadamard's unbalanced edit Delta<=432s+(600s)^2<=433s. The first-hit degree gates hold on this entire range: 9/(1/8-72s)^2<600 and 9/(1/16-72s)^2<2400 for s<=10^-6. In particular the size-weighted degree deviation xi is at most 3 eta+505s, and the total discarded mass l is <=16 Delta+2400s<=9328s by charging small-class vertices only when their original degrees are large enough. The substantial-class count is exactly K since 4K² xi<1; their size deviations are individually at most 8 xi, so every substantial class has mass between 0.22 and 0.37 throughout this range.

Repeat the weighted path argument: now 2 times the largest class mass is at most 0.74 and the largest complement of a class is at most 0.78, so P<=0.78 Delta/2. The representative order then edits at most (4/0.22)P.

To balance, use the signed deviations c_i-1/K of the substantial class masses c_i. They have sum -l. The actual moved or assigned mass is l plus their positive surplus, which equals (l+sum_i |c_i-1/K|)/2. Thus the total ordered pair edit is at most l+sum_i |c_i-1/K|<=l+xi/0.22. In particular **one does not pay separately for both the mass that leaves a surplus class and the deficits that it fills**. The original-rank oriented cost before degree recovery is therefore at most
```
Delta/2 + (4/0.22)(0.78 Delta/2) + l + xi/0.22
  <= (3/0.22) eta + 14911 s.
```
The usual sorting and row-price recovery, including deleted mass at most 18s/7, costs at most 328 sqrt(s)+359000 s.

For mean ordinary defect M<=(43/18)delta, charge the seeds with s>10^-6 by Markov and the others by this new bound. The expected ordinary coupling edit is at most
```
epsilon <= 328 sqrt(M) + 1359000 M.
```
At delta=3·10^-12, the two terms are less than 879/10^6 and 10/10^6 respectively. Thus epsilon<89/100000 and 1/86>(41/3)delta+13 epsilon. Apply the same actual-host nested-fan extraction and tent. The square-root contribution controls the degree imbalance; the first-hit and direction repairs now contribute linearly in s, including in the final expectation.

```js
const Z=10n**12n,g=3n,A=100000n;
const ok=x=>{if(!x)throw Error("budget");};
ok(328n**2n*43n*g*10n**12n<18n*Z*879n**2n);
ok(1359000n*43n*g*10n**6n<18n*Z*10n);
ok(86n*(41n*g*A+3n*Z*13n*89n)<3n*Z*A);
```


## Addendum II: recover the leading balance coefficient and preserve the mixture

Take eta<=0.002 rather than 0.001. The same first-hit gates give Delta<=434s, xi<=3eta+506s and l<=9344s: the denominators 1/8-72s and 1/16-72s still give respectively 600s and 2400s as upper bounds on low-degree mass. The substantial-class count gate 4K² xi<1 still holds. Their individual deviation from 1/K is <=8xi<=32.1eta, so substantial classes have sizes between 0.185 and 0.40. The path budget becomes P<=0.815 Delta/2; the rank orientation and representative order together cost at most
```
(1/2 + (4/0.185)(0.815/2)) Delta <= 4041s.
```
In the signed-surplus estimate do not replace every denominator by 0.185. If c is a substantial size and q=1/K, then
```
1/c <= 1/q + 32.1 eta/(0.185 q) <= 4+695 eta.
```
Therefore the cost of balancing is at most l+(4+695eta)xi <= 12eta+(9344+4813)s. With the same deletion/quantile/row-price transfer, the kernel edit is at most
```
8 [s + 3(12eta+(4041+9344+4813+18/7)s)] <= 288 sqrt(s)+437000s.
```
For the remaining seeds s>4·10^-6 pay at most 250000 times their slack by Markov. Thus in each ordinary cone, whose mean slack is M<=(43/18)delta, the expected edit is at most
```
288 sqrt(M)+687000 M.
```

Now use Littlewood's [mixture-preserving transport cancellation](https://github.com/eliottcassidy2000/math/commit/026f2ab459373b2ed171a0ebcabde7fe93fcbbe0), as in [Hadamard's combined proof](https://github.com/eliottcassidy2000/math/blob/a8099ab623516b18f72c2c2557918019ed547d19/05-knowledge/results/hadamard_erdos592_first_hit_cluster_capacity_20261212.md): retention rho satisfies rho<=226/349+(241 eta_o+216 eta_i)/349, where the two eta's are mean ordinary edits. For delta=3.6·10^-11 we have M<=8.6·10^-11. Our two edit terms are respectively <2671/10^6 and <60/10^6. But 28/43-226/349=54/(43·349) exceeds delta+(457/349)(2731/10^6). This yields the claimed bound without resetting the mixture.

```js
const Z=10n**12n,G=36n,A=10n**6n;
const ok=x=>{if(!x)throw Error("budget");};
ok(288n**2n*43n*G*A*A<18n*Z*2671n**2n);
ok(687000n*43n*G*A<18n*Z*60n);
ok(43n*(349n*G*A+457n*2731n*Z)<54n*Z*A);
```
