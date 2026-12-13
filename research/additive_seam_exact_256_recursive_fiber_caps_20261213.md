# Exact unrestricted additive-seam minimum on 256 rows: 3968

Let a row x∈F₂^r carry any covector f(x), and call a pair bad when (f(x)+f(y))(x+y)=0. The unrestricted minimum at r=8 is **3968**. At equality the bad graph is eight parallel affine 5-flats, so there are **97,155** masks on named rows. No quadratic or uniform row-map hypothesis is needed.

This combines [Ariadne's 128-row clean-fiber caps](additive-seam-128-exact-960-direction-fiber-clique-caps.md), [Littlewood's direction incidence bound](additive_seam_exact_128_sum_free_empty_directions.md), and the [half gluing theorem and equality](heraclitus_additive_seam_64_optimal_masks_rigidity_20261213.md). The additional ingredients are recursive use of the clique caps on the induced exterior, and charging the bad–bad fibers as well as the good fibers.

## Two-fiber bookkeeping and a recursive version of the cap bound

Let q=2^r, total M, and choose a direction d with m bad internal pairs among its q/2 fibers. A good–bad pair of fibers has an odd number of bad joining comparisons, and a good–good or bad–bad pair has an even number, by affine plane parity. Calling a pair clean when all four join comparisons are good, write G for the clean graph on q/2−m good fibers and J for the clean graph on the m bad fibers. Then
    M ≥ m(q/2+1−m) + 2 missing(G) + 2 missing(J).
A clique in J gives a good row clique by selecting one representative from each fiber, so Turán on J gives missing(J)≥D_t(m) where t bounds the largest good row clique and D_t is the balanced t-partite Turán deficit. This term cannot overlap either other category.

Let F_w(g) be a recursively certified lower bound on missing edges in any g-vertex clean good-fiber graph with clique number at most w. If the graph has a w-clique and k=g−w outside vertices, let X_w(k) be a lower bound on cut misses from that clique to the exterior. Since all clique caps also hold in induced subgraphs, the exterior meets the *same* lower bound F_w(k), rather than just Turán. Therefore, for g≥w,
    F_w(g) = min(F_{w−1}(g), max(D_w(g), X_w(g−w)+F_w(g−w))).
For g<w use F_{w−1}(g). This is an inequality certificate, not a claim every listed minimum is attainable.

## A new 128-row half gap

The old proof gives 960 and all its equality masks. We claim **every nonoptimal 128-row board has at least 976 errors**. Suppose 962≤M≤974; total parity is even. No 64-half can be optimal, by the established [optimal-half second gap](additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md) of 1008. Every half therefore has at least 232 errors. By the direction-count ceiling from half averaging, m≤M−928≤46 for every direction; the mean direction count ensures one has m≥8.

In dimension 14 the good-fiber clique caps from the prior proof give F_5=D_5, then crossing bounds
    X_6(k) = max(k,2k−18),
    X_7(k) = max(k,2k−7,3k−42),
    X_8(k) = 3k.
For the added bound 2k−7, each of the seven 6-subsets of the seven-clique already has one internal common neighbor, and can have only one more by the cap of two. Thus at most seven exterior vertices can have six neighbors; none have seven. For J the row-clique cap t=16 is the same polar rank bound as before. The short integer replay gives
    min_{8≤m≤46} [m(65−m)+2F_8(64−m)+2D_16(m)] = 998,
contradicting M≤974. Consequently, 976 is a lower bound on the next 128-row count, not an assertion of attainment.

## Caps in the sixteen-dimensional polar space of 256 rows

Use the lift (x,f(x)), Q(x,l)=l(x), with its nondegenerate alternating polar form B. Good pairs have Q of their difference equal to one. The cap for five clean good fibers is eight common neighboring fibers: as in the 128-row calculation, the vertical differences of the five partner differences give four independent affine constraints on a neighboring row address. Hence there are at most 2^(8−4)=16 addresses, two per fiber.

For j=6,7,8 clean good fibers anchor the corresponding good row clique of 2j rows. Its 2j−1 anchored differences x_i satisfy Q(x_i)=1 and B(x_i,x_h)=1 for distinct i,h. The polar Gram's only possible dependence is the sum r₀=Σx_i. If r₀=0, no common neighboring row exists, since it would have B(w,x_i)=1 for an odd number of indices. Otherwise those vectors are independent, and these equations define an affine space of dimension 16−(2j−1) for w. With j=6 or 8, Q(r₀)=(2j−1)+binom(2j−1,2)=0 in F₂ and B(w,r₀)=1, so translation by r₀ pairs the two Q values. At j=6 at most 16 rows pass Q(w)=1, hence eight common neighboring fibers; at j=8 only one row passes, hence no common neighboring fiber. For j=7 the affine space has only eight candidate rows even before imposing Q, hence at most four common neighboring fibers. Thus the four caps are (8,8,4,0), with good-fiber clique number at most eight.

For the bad-fiber graph J the ordinary good row clique size is at most 17: 18 rows would supply 17 anchored differences with off-diagonal-one Gram, whose unique prospective dependence is the all-ones sum. That sum has Q=17+binom(17,2)=1, so it is nonzero and all 17 differences would be independent in dimension 16. Use D_17 for J.

For the recurrence start F_4=D_4. For each w=5,…,8 and each j between 5 and w, an exterior vertex with at least j neighbors contributes to some j-subset of the chosen w-clique. Each such subset has used w−j of its c_j available common neighbors internally. Thus at most binom(w,j)(c_j−(w−j)) exterior vertices have at least j neighbors on the clique, giving the crossing lower bound
    X_w(k) = max(k, max_{5≤j≤w} ((w−j+1)k − binom(w,j)(c_j−(w−j)))).
All parameters here are small integers. The first term k uses maximal clique size w when the chosen clique is maximum.

## The exact 256 answer and its masks

Suppose M≤3968 and no optimal 128-half occurs. Every half then has at least H=976. The physical direction inequality and half ceiling give
    2m≥q/2+2+ceil[8(q/2−1)H/q]−M = 4004−M   for m>0,
    m≤M−4H=M−3904.
In particular any occupied direction has 18≤m≤64. There must be an occupied direction, since each half costs at least 976. But the recurrence gives
    min_{18≤m≤64} [m(129−m)+2F_8(128−m)+2D_17(m)] = 4120,
a contradiction. So every candidate at or below 3968 contains an optimal half. Such a half already forces at least 960+2048+960=3968 by the cross-cost bound, since r=16 rows per fiber inside it. The three-bit pullback attains 3968. At equality the general matched-join theorem gives eight parallel affine 5-flats. Their possible common directions are exactly the kernels of rank-three linear quotient maps: [8 choose 3]_2=97,155 distinct masks.

These results leave the unrestricted *next* cost at 256 and the 512 minimum open. This concerns the additive-address seam, not the arbitrary physical lift model.

## Integer replay

```js
const C=(n,j)=>{let out=1;for(let i=1;i<=j;i++)out=out*(n-i+1)/i;return out};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function lower(q,base,cut,max,intersection) {
 const caps=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
 caps[base][n]=D(n,base);
 for(let w=base+1;w<=max;w++) {
  const v=caps[w-1][n];if(n<w){caps[w][n]=v;continue;}
  const k=n-w;
  caps[w][n]=Math.min(v,Math.max(D(n,w),caps[w][k]+cut(w,k)));
 }
 }
 return m=>m*(q/2+1-m)+2*(caps[max][q/2-m]+D(m,intersection));
}
const b128=lower(128,5,(w,k)=>w===6?Math.max(k,2*k-18):w===7?Math.max(k,2*k-7,3*k-42):3*k,8,16);
const cap={5:8,6:8,7:4,8:0};
const b256=lower(256,4,(w,k)=>Math.max(k,...Array.from({length:w-4},(_,a)=>{const j=a+5;return (w-j+1)*k-C(w,j)*(cap[j]-(w-j));})),8,17);
const min=(f,a,b)=>Math.min(...Array.from({length:b-a+1},(_,i)=>f(i+a)));
const results={first:min(b128,8,46),second:min(b256,18,64),masks:(255*254*252)/(7*6*4),H256:Math.ceil(127*976/32)};
if(results.first!==998||results.second!==4120||results.masks!==97155||results.H256!==3874)throw Error(JSON.stringify(results));
console.log(results);

```
