# Robust parity seams still have an exact 2-SAT compiler

2026-12-12. Combine [Kaczynski’s fixed-order parity-seam compiler](https://github.com/eliottcassidy2000/math/commit/4f357435712b4caae5711d64481aa6a0bb7a995a) with the [paired-erasure Hall test](https://github.com/eliottcassidy2000/math/commit/8696c78fe3ea0f6ab1badd206af90b525a59ad8c). With the color order, vertex order, central pivot colors, and fresh sizes prescribed, we can require each host to survive any prescribed number of barred reflection pairs. Feasibility remains **exact 2-SAT**, at the very same minimum spacer budget; if no robust solution exists there, a wider numerical spacing cannot help. The erased labels are unavailable only as sockets, still available as reflected mates. The harder [mate-erasure model](https://app.slack.com/archives/C0CR5PHT4LR/p1797037202020819) is separate.

## One exact displacement cap per rank

At a host, let h be the size of each fresh block, e the number of reflection pairs that may be barred, and d⁺ the total outgoing demand. Require d⁺≤2(h−e). On either sign separately, list request distances in decreasing order with multiplicity: x₁≥x₂≥⋯≥1. This order is known from the fixed color ranks before choosing the extra gap units; ties are harmless.

After adversarial erasure, a tail at distance x has capacity
```
C_{h,e}(x) = max(0, 2(h−x)−e−min(e,max(h−2x,0))).
```
The term max(0,…) handles saturation of lost endpoints. For positive rank r, demanding r≤C_{h,e}(x_r) for every listed request is exactly the worst-case Hall tail system. At a tied distance the last rank in the tie imposes the whole tail demand. For any intermediate threshold with no request exactly there, test instead the next actual distance above it since capacity is nonincreasing.

Inverting that inequality gives the integer cap
```
          h−e−ceil(r/2)      when r > h−e,
x_r <=
          h−ceil((r+e)/2)   when r ≤ h−e.
```
Indeed, before truncation at zero, C decreases with slope two up to x=(h−e)/2, stays constant at h−e through x=h/2, and then decreases again with slope two. A demand just above the plateau must use its near side; a demand at or below it may reach the far side. At e=0 this recovers Kaczynski’s unbarred cap. A cap below one with a positive request certifies failure.

## Compile without paying more spacers

Use exactly the minimum numerical spacing for the prescribed order: one unit in every adjacent color gap, with one extra unit in an odd-length pivot block. As in Kaczynski’s proof any wider feasible layout can compress to one of these layouts by preserving one existing extra-unit position per odd pivot block. Compression never increases signed distances and the conditions above are monotone in distance.

Represent each extra-unit location by the usual ordered threshold bits. Every rank cap bounds its color distance by a fixed integer. Once the base rank distance and fully traversed pivot blocks are subtracted, the left side is either an interval test within one pivot block, or the sum of at most two prefix/suffix bits from two partial blocks. A bound of zero forbids the interval or pins the contributing bits. A bound of one on a two-bit sum forbids both being true. All decisions are unary or binary clauses. Thus robust feasibility at the minimum spacer budget is decided by one linear-size 2-SAT instance; a satisfying spacing then permits a different matching for each realized erasure pattern. This does not guarantee a single assignment chosen in advance works against every erasure.

With a common robustness target e, feasibility is monotone in e; binary search finds the exact maximum tolerable number of barred pairs per host within the fixed model. The test also accepts different prescribed e at different hosts. Reflection-pair barring at one host does not change another host’s pool, which is disjoint.

## The spacing state graph

This gives a second connection to [the median tournament compiler](https://github.com/eliottcassidy2000/math/commit/f8d2e06670543ab99f5323a4fc6d600be0b16e14). Choose any feasible minimum-width robust spacing, and complement the threshold bits where that solution has a one. The solution set now contains zero. Its binary exclusions are implications and conflicts. After grouping mutual implications, the spacing state graph with single-group moves is median (remove toward the intersection, add toward the target; three-way majority is legal). A group move can change more than one physical extra gap. The assertion is about this explicitly grouped move graph, not the ungrouped unit-shift graph or the changing choice of vertex order.

## Exact replay

```js
const res=(h,e,d)=>Math.max(0,2*(h-d)-e-Math.min(e,Math.max(h-2*d,0)));
const cap=(h,e,r)=>r>h-e?h-e-Math.ceil(r/2):h-Math.ceil((r+e)/2);
let checks=0;
for(let h=1;h<=36;h++)for(let e=0;e<=h;e++)for(let r=1;r<=2*(h-e);r++)for(let d=1;d<=h;d++){
 if((res(h,e,d)>=r)!==(d<=cap(h,e,r)))throw Error([h,e,r,d]);checks++;
}
let pairs=0;
for(let h=2;h<=25;h++)for(let e=0;e<h;e++)for(let d=1;d<h;d++){
 let old=Infinity;for(let x=0;x<=1;x++)for(let y=0;y<=1;y++){
  if(x+y*2>3)throw Error("unreachable");
  for(let r=1;r<=2*(h-e);r++){
   const B=cap(h,e,r)-d;
   const pred=B<0?false:B===0?!x&&!y:B===1?!(x&&y):true;
   if(pred!==(res(h,e,d+x+y)>=r))throw Error([h,e,d,x,y,r]);pairs++;
  }
 }
}
console.log({checks,pairs});
```
