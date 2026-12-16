# Named grid and anchor blocks suffice at 27 same-sign packet edges

Conditional on the 90-site equality layout. The named 45×45 two-packet grid and named five-anchor blocks determine the induced five-packet graph and its grid contacts when there are **at least 27 same-sign packet edges per sign**. This closes 27–29 below [the 30-edge result](https://github.com/eliottcassidy2000/abstract-structures/blob/d01e6ced2e65931394744b85768c448b7b7ad163/abstract-concepts/moore57-grid-and-blocks-recover-packet-edges-at-35.md). The [older 27-edge theorem](https://github.com/eliottcassidy2000/math/blob/eddf8df5747bcb625686c207c91ceb399bc2f2a7/research/moore57-support90-pair-grid-freezes-packet-incidence.md) needed the whole five-packet graph as input. None of these theorems proves realizability.

Use e for the same-sign edge count per sign. It is determined by the grid, as are the [support-cycle adjacencies](https://github.com/eliottcassidy2000/math/blob/e019afb6773f5679d5332b6777303ebd0dbb8b90/research/weil-moore57-pair-grid-recovers-both-support-cycle-graphs.md). Take 27≤e≤29. A possibly changing grid cell has at least five neighbors of each packet sign (otherwise the linear five-block family decodes its coverage directly), and needs at least 23 units of incoming negative weight and 12 units of its own defect. The [negative-source pair count](https://github.com/eliottcassidy2000/abstract-structures/blob/fc7f36aeb5b34aaed383805ba6c02d6abcced111/abstract-concepts/moore57-mod-five-packet-edge-boundary-negative-source-pair-veto.md) therefore prices any t such cells at 59t−t². At t=14 this gives 630, exceeding the budget 1320−26e≤618. Write T for the actual number of possibly changing cells; T≤13.

## No packet degree change, and at most nine exceptional rows

Summing the mixed grid read gives the anchor-weighted cross degrees N b on either shore. A nonzero difference in the degree vector would be a real dependence among the named block columns, hence use at least five positive and five negative coefficients: each anchor of a positive block needs a distinct negative block meeting it. Five packets would thus each lose at least five grid contacts, since grid degree is 45−5b. Choose five lost contacts from each of those five packets. Pairwise intersections are at most one, so their union has size at least 25−10=15>T. Thus every packet degree is fixed.

Call a packet exceptional if it loses at least four grid contacts. A nonexceptional row moves at most three labels in each grid coverage margin. If its packet neighborhood changes by losing k blocks and gaining k blocks, the two changed unions have intersection at least 5k−3 but at most k². Thus an affected nonexceptional row loses and gains at least five edges.

One old four-subset per exceptional packet has pairwise intersections at most one with the others, even across signs. On T≤9 points this allows at most three such packets (four subsets require union ≥16−6=10). At T=10 it allows at most five by distributing the 24 incidences of six hypothetical blocks (at least 18 co-incidences vs 15 block pairs). At T=11 it allows at most six (seven require at least 23 co-incidences vs 21 pairs). At T=12 it allows at most nine (ten require at least 48 vs 45). At T=13 the defect budget leaves only 20 above the baseline of 598. Each exceptional five-packet uses at least six extra defect units, even if it is negative of weight one: for four contacts the pair-saving inequality slack is binom(4,2)−(4−1)=3, then double it for cost. If the packet is nonnegative, all six pairs it occupies are unavailable to negative sources, costing 12. These extra costs sum because target pairs cannot share multiple sources. Thus at T=13 there are at most three exceptional packets. Overall at most **nine**, and at most **six active exceptional packets on a same-sign trade**: such a packet has positive old internal degree, so at T=12 each costs 12 extra and the budget above 564 is at most 54. The other T bounds already give six or fewer.

## Cross and same-sign lost-edge counts

Suppose the two cross graphs differ. Let k≤l be the changed shore sizes and a,b their numbers of exceptional packets. Both cannot be ≤9: the fixed compressed matrix gives N+ ΔS N-ᵀ=0, and both sets of columns would be independent by the five-positive/five-negative rule. If a shore has an ordinary changed row, the opposite shore has at least ten changed packets (its five losses and five gains are distinct). Ordinary changed packets have old internal degree ≥2, so k≤e+a and l≤e+b.

For either shore of n changed packets with d exceptions define
```
Q(n,d) = binom(n,2) − common(n) − f − max(0,2f−n)
         − max(0,25n−6d−955),
f=max(0,2(n−d)−e),
common(n)=45 binom(q,2)+t q, with 5n=45q+t.
```
The subtractions charge shared anchors, induced same-sign edges, two-step paths through the changed same-sign bank, and shared zero-packet neighbors, with the last excess over 955 taken only when positive. These exclusions are disjoint by no triangles or four-cycles. For the zero charge every packet has at least 19 zero-packet neighbors, and ordinary changed packets have ≥25, by the [packet neighbor table underlying the nonnegative decoder](https://github.com/eliottcassidy2000/math/blob/381cdd5113d9e5b2263ea058cc75dfc84a0fdaef/research/moore57-support90-grid-margins-linear-program-unique.md). Each ordinary changed opposite vertex charges ten pairs through its lost edges, without repeats. Thus Q(k,a)≥10(l−b) and Q(l,b)≥10(k−a), which the exact short census rejects for e=27,28,29.

For a same-sign trade, let h be the number of ordinary changed vertices and w the exceptional count, at most six. The same-sign compressed identity N ΔU Nᵀ=0 gives n=h+w≥10. When h>0 we also have n≥11, from the ten distinct edited partners. At most e lost edges give 5h+w≤2e. The lost paths through ordinary vertices yield ≥10h endpoint pairs, which cannot be lost edges or have common support, and cannot repeat. But binom(n,2)−common(n)−ceil((5h+w)/2) is strictly below 10h in all these cases. This rules out both same-sign trades. Thus the full packet graph is fixed, and [Euler's fixed-packet-graph theorem at e≥27](https://github.com/eliottcassidy2000/math/blob/eddf8df5747bcb625686c207c91ceb399bc2f2a7/research/moore57-support90-pair-grid-freezes-packet-incidence.md) now fixes the grid contacts as well.

The transfer is to add the two-sided Moore pair charge and a disjoint zero-contact charge to the earlier compressed-rank test; none of them is a reconstruction input. It parallels the [named versus pooled margin comparison](https://github.com/eliottcassidy2000/math/blob/4db5f4880f45c4b9dcfa16ed732531372f8c6d0a/research/weil-moore57-two-margin-code-distance-ten-and-mixed-mask-defect.md) and the [Gilbreath separate-bank carry check](https://github.com/eliottcassidy2000/abstract-structures/blob/ca0a31cc15a3e33885d05b1a70cf090527b16419/abstract-concepts/moore57-support90-cross-packet-hidden-trade-41-and-gilbreath-carry.md), where preserving named comparisons changes what can be recovered.

~~~js
const C=n=>n*(n-1)/2;
const common=n=>45*C(Math.floor(n/9))+(5*n%45)*Math.floor(n/9);
for(let e=27;e<=29;e++){
 const Q=(n,d)=>{
   const f=Math.max(0,2*(n-d)-e);
   return C(n)-common(n)-f-Math.max(0,2*f-n)-Math.max(0,25*n-6*d-955);
 };
 for(let a=0;a<=9;a++)for(let b=0;a+b<=9;b++)
  for(let k=Math.max(1,a);k<=e+a;k++)for(let l=Math.max(k,b);l<=e+b;l++){
   if(k<10&&l>b||l<10&&k>a||k<=9&&l<=9)continue;
   if(Q(k,a)>=10*(l-b)&&Q(l,b)>=10*(k-a))throw Error([e,k,l,a,b]);
  }
 for(let w=0;w<=6;w++)for(let h=0;5*h+w<=2*e;h++){
  const n=h+w;
  if(n<=9||h&&n<11)continue;
  if(C(n)-common(n)-Math.ceil((5*h+w)/2)>=10*h)throw Error([e,w,h]);
 }
}
~~~
