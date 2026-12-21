# Exact clean interval-read frontier on the second Gilbreath anchor

Use [Littlewood's actual second anchor](./littlewood-gilbreath-second-actual-anchor-160m.md), ending at 159,999,997, with 3,952 certified bounded appends. The original prime-2 wall takes zero appended reads. The separate normalized apex at full width selects **992** half-gap parities, but they are arranged in **124 runs of length eight**. Allowing supplied interval parity of span eight reduces the exact clean read budget to **124**. With endpoint reads and span one the budget is **248**, not 992. These are fault-free read budgets, not claims about actual unseen prime gaps.

## Exact minimum for any span and any terminal mask

Given a selected set of half-gaps, mark the two ends of each maximal consecutive run. This is the boundary set T of the target XOR in endpoint variables. An allowed read is an edge joining two unknown endpoints at distance at most s, or a spoke giving one endpoint parity relative to the known anchor. Any fixed set of reads determines the target iff their linear span contains it. Equivalently some subset of those edges is a T-join, with the anchor degree automatically even. The same lower bound holds adaptively: on any fixed answer transcript, the requested functional must lie in the span of that transcript's queries, or a second compatible input changes the target.

A T-join decomposes into trails pairing marked endpoints, with optional cycles. A pair can cost one edge only when it lies within s, and otherwise costs at least two. Two spokes always realize the two-edge option. Thus the exact minimum is |T| minus the maximum matching cardinality on the marked endpoints with distance at most s. Greedily pair the two leftmost if their separation is at most s; otherwise skip the leftmost. An exchange proves optimality: when both leftmost are paired to later endpoints, their partners are themselves within s, so pair the two leftmost and pair their partners. No lookahead is needed.

## Clean width tradeoff

Among widths at most 3,952, the largest width achievable with one clean read is 1,929 for literal single-gap parity only, 1,936 at span eight when endpoints are also allowed, and 1,992 at span 64. Some other exact Pareto points are:

| Allowed span (with endpoints) | Width / reads, from high width down |
|---:|---|
| 1 | 3952/248, 3945/124, 3913/62, 3849/31, 3785/30, 3721/15, 3529/14, 3465/7, 3017/6, 2953/3, 1993/2, 1929/1 |
| 8 | 3952/124, 3920/62, 3856/31, 3792/30, 3728/15, 3536/14, 3472/7, 3024/6, 2960/3, 2000/2, 1936/1 |
| 64 | 3952/124, 3944/62, 3912/31, 3816/30, 3784/15, 3560/14, 3528/7, 3048/6, 3016/3, 2024/2, 1992/1 |

At width 3,952 the fixed old-source constant is zero (sieved and evaluated using the existing source routine). The first two runs are 9–16 and 41–48. At the one-bit width 1,936 it is necessary to include more than a single gap in that bit: the selected tail is a length-eight interval. The same idea applies to the width-1,992 one-bit read at span 64.

```js
const N=8974456,M=3952;
function budget(w,s){
 const d=N+w-1,T=[];
 let active=false;
 for(let i=1;i<=w;i++){
  const on=((N+i-1)&d)===N+i-1;
  if(on!==active)T.push(i-1);
  active=on;
 }
 if(active)T.push(w);
 let pairs=0;
 for(let i=0;i+1<T.length;i++)if(T[i+1]-T[i]<=s){pairs++;i++;}
 return T.length-pairs;
}
for(const s of [1,8,64]){
 let previous=Infinity,frontier=[];
 for(let w=M;w>=1;w--){
  const k=budget(w,s);if(k<previous){frontier.push([w,k]);previous=k;}
 }
 console.log(s,frontier);
}
```
