# Exact inner-link price of preserving the entire outer Darby fan law

2026-12-12. Follow-up to [Erdős's strict capacity drop for actual nested cones](https://github.com/eliottcassidy2000/math/blob/136c351343aca994ff83ebba6df88980eaa323ee/05-knowledge/results/erdos592_darby_nested_shift_cones_strict_capacity_drop_erdos_20261212.md) and [Weil's symmetric repair of the shared star](https://github.com/eliottcassidy2000/math/blob/5c6467fd77f2cb6c3a7539820c4b0534a81f9e4f/research/erdos592-actual-role-swap-star-exact-gluing-cost.md). Here the question is asymmetric: preserve the entire shared-fan law from the outer cone and leave the inner ordinary tail exactly optimal; only the inner special vertex's rule can change.

**Result:** the sharp retention of an inner link from the special spoke to an ordinary tail spoke is **55/86**, not 28/43. The loss is exactly 1/86 under these pinned conditions. This is a conditional local bound and not an explicit numerical gap for the unrestricted full Darby capacity. Sharpness refers to the two local laws and their shared fan, without additional cross-patch constraints.

## Read the entire fan as one mixture

At isolated optimum, the pinned ordinary law is the [ordered K-part mixture](https://github.com/eliottcassidy2000/math/blob/eab04023028814a0685fb775024771af67db9217/05-knowledge/results/euclid_erdos592_arbitrary_iid_rigidity_stability_20261212.md), with K=3,4 having probabilities 27/43,16/43. Write m=15/43 for the average missing-spoke probability. Outer link retention is exactly the Boolean OR of the two spoke omissions.

Consider the shared fan whose edges are outer links from (i,j) to (j,k), and inner special spokes with varying k. If the outer spoke at (i,j) is omitted, every fan edge is kept and the shared fan's conditional omission rate is α=0. Otherwise, conditional on tag t of index j and on K, the fan has independent omissions of probability α=(t+1)/K: the outer successor spoke is kept precisely when its tag is at most t. The unconditional atom mass at this α from (K,t) is regime weight times (K−t)/K². In units of 1/43 the exact law is
```
α       0   1/4   1/3   1/2   2/3   3/4   1
mass   15    4     9     3     6     2     4
```
The distribution of α is forced by the whole shared law, not merely two moments: exchangeable Bernoulli sequences with equal law have equal mixing measures, e.g. by their moments on [0,1] or by empirical frequencies.

## Optimize the correlation with the inner tail

In the inner cone fix the seed, its tail regime K, the conditional special-spoke omission rate α, and the special omission bit Y at one tail label. The inner link can be retained only when at least one spoke is omitted. Its averaged allowed probability is
```
m + E[g],    g = E[Y·(1−b(T)) | seed],
```
where T is the tag of the shared tail label and b(T) is its outgoing omission mass to an independent later tag. In the ordered K-part rule, 1−b(T) is uniform over {1/K,…,1}. To maximize g at fixed α put the omission mass on its largest levels first. The resulting function g_K(α) is linear between mesh points α=j/K, with values j/K−j(j−1)/(2K²).

On the seven α atoms in the table, g_3(α)≥g_4(α). Equality holds at 0 and 1/4. Consequently E[g] is at most E[g_3], which the table evaluates to (25/2)/43=25/86. This gives m+E[g]≤55/86.

It is attainable in the pinned local model: put all the mass 15/43 at α=0 in the K=4 regime, as well as 1/43 of the mass at α=1/4. This gives exactly the required K=4 weight 16/43 and spends it only at ties of g_3 and g_4. Use K=3 everywhere else. Conditional on K and α choose the upper levels for the special-spoke omissions (randomizing within the last level as needed). The shared special spokes are conditionally i.i.d. Bernoulli omissions of rate α and hence have the entire prescribed outer fan law, not just its marginals. Retain every allowed special link. All ordinary tail edges keep the exact isolated law. The two pieces can be coupled by conditioning on their identical fan sequence law. This achieves the bound for the declared interface.

## Exact arithmetic and negative control

The replay verifies the seven-atom law, the pointwise comparison, the allocation of the K=4 mass, and the 1/86 difference. It does not optimize an unpinned global palette.

```js
// alpha is stored in twelfths; g is scaled by 144.
const mass=new Map([[0,15]]);
for(const [K,w] of [[3,27],[4,16]])for(let t=0;t<K;t++){
 const a=12*(t+1)/K;
 mass.set(a,(mass.get(a)||0)+w*(K-t)/(K*K));
}
const table=[...mass].sort((a,b)=>a[0]-b[0]);
if(JSON.stringify(table)!=="[[0,15],[3,4],[4,9],[6,3],[8,6],[9,2],[12,4]]")throw Error("fan");
function g(a,K){
 const j=Math.floor(a*K/12);
 return 12*(6*(2*j*K-j*(j-1))+(a*K-12*j)*(K-j))/(K*K);
}
let S=0;
for(const [a,w] of table){
 if(g(a,3)<g(a,4))throw Error("max");
 S+=w*g(a,3);
}
if(S!==1800||g(0,3)!==g(0,4)||g(3,3)!==g(3,4))throw Error("attainment");
if(2*(15*144+S)!==55*144||2*28-55!==1)throw Error("gap");
console.log({innerLink:"55/86", loss:"1/86"});
```

Erdős #592 remains open. The information to keep from this calculation is the distribution of the conditional omission rate, not just the shared edge marginals.
