# Complete one-step prime-probe blindness need not persist through actual appends

This combines [Littlewood's prime-valued blindness on unedited local windows](https://github.com/eliottcassidy2000/math/blob/e5e3285a683c173c0ec78f986de6f88850d6db2d/research/littlewood-gilbreath-untouched-prime-probe-blindness.md) with [Hardy's four common real pulses](https://github.com/eliottcassidy2000/math/blob/7bb56fb5e19abe8418b17453ec0ed4174956b2dc/research/hardy-gilbreath-four-common-prime-appends-cooling.md). There are two actual consecutive-prime windows whose first-cooling functions agree on the **union** of all hypothetical prime-valued inputs at their two bases, yet continued feeding of identical actual prime half-gaps separates them.

The bases are 3190211 and 184571. Their five-height fronts are (2,10,1,2,1) and (2,2,1,10,1), with the same full mod-4 row, hot mask, histogram, first height and apex. In the same-depth convention, site d>=1 qualifies when its old height is at least 2 and its new height at that depth is at most 1. The only distinguishing positive half-gaps are (4,5,6,10,11,12,13,14). Proper-divisor pairs for the proposed labels at the two bases are respectively (47,131),(3,3),(1237,7),(11,11),(3,3),(5,5),(17,7),(3,3). No larger h can cool beyond the total height plus one.

The actual continuation has four common half-gaps **(3,15,1,9)**. The first two give common cooling indices 1 and 5. On the third they split, 6 versus 4, and on the fourth they give 7 versus none. At the intermediate bases after the first pulse, allowed hypothetical probes already distinguish the fronts at 27 and 28, but the real half-gap is 15. Thus a separating prime-valued probe can become available before a separating *least* prime-valued probe arrives.

A second witness fixes the first two old heights and uses width seven: bases 2519947 and 951367, fronts (3,2,6,2,1,0,1) and (3,6,2,2,1,0,1). The full distinguishing set is (1,5,6,7,8,9,10); divisors for both bases are respectively (3,3),(11,7),(13,11),(3,3),(83,601),(5,5),(3,3). The two common genuine half-gaps are 3 and 8, giving first cooling 1/1 and then 4/3.

The [staircase address and survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), [prime-wheel adjacent-pair threshold](https://github.com/eliottcassidy2000/abstract-structures/blob/5e5a98990a79817f3c12ece8db2e74b1a1307809/abstract-concepts/gilbreath-first-cooling-prime-wheel-adjacent-pair-threshold.md), and [cap-three dyadic delay](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md) charts separate three logically distinct outcomes: a mark is inaccessible now, its effect persists through an append, and its eventual first appearance depends on the permitted entrance sequence. The witnesses do not compare full histories anchored at prime 2.

## Exact replay

```js
function prime(p){
  if(p<2)return false;
  for(let d=2;d*d<=p;d++)if(!(p%d))return false;
  return true;
}
function append(a,h){const b=[h];for(const v of a)b.push(h=Math.abs(h-v));return b;}
const first=(a,b)=>a.findIndex((v,i)=>i>0&&v>=2&&b[i]<=1);
function run(w,n){
 const [p,q]=w;
 for(const t of w){
   const all=[];for(let x=t[0];x<=t.at(-1);x++)if(prime(x))all.push(x);
   if(all.join()!==t.join())throw Error("not consecutive");
 }
 const gaps=a=>a.slice(1).map((v,i)=>(v-a[i])/2);
 const [g,k]=w.map(gaps);
 function old(g){let a=[];for(const h of g.slice(0,n))a=append(a,h);return a;}
 let a=old(g), b=old(k),ds=[], seq=[];
 if(a.map(x=>[x%4,x>=2]).join()!==b.map(x=>[x%4,x>=2]).join()||
    [...a].sort().join()!==[...b].sort().join())throw Error("old summary");
 for(let h=1;h<=1+Math.max(a.reduce((s,x)=>s+x),b.reduce((s,x)=>s+x));h++){
   if(first(a,append(a,h))!==first(b,append(b,h))){
      if(prime(p[n]+2*h)||prime(q[n]+2*h))throw Error("initial distinction");
      ds.push(h);
   }
 }
 for(let i=n;i<g.length;i++){
   if(g[i]!==k[i])throw Error("feed");
   const x=append(a,g[i]),y=append(b,k[i]);
   seq.push([g[i],first(a,x),first(b,y)]);a=x;b=y;
 }
 return [ds.join(),seq.map(x=>x.join()).join(";")];
}
const long=run([
 [3190153,3190163,3190181,3190183,3190207,3190211,3190217,3190247,3190249,3190267],
 [184517,184523,184553,184559,184567,184571,184577,184607,184609,184627]],5);
const wide=run([
 [2519873,2519879,2519899,2519911,2519921,2519939,2519941,2519947,2519953,2519969],
 [951281,951283,951299,951331,951341,951343,951361,951367,951373,951389]],7);
if(long[0]!=="4,5,6,10,11,12,13,14"||long[1]!=="3,1,1;15,5,5;1,6,4;9,7,-1"||
   wide[0]!=="1,5,6,7,8,9,10"||wide[1]!=="3,1,1;8,4,3")throw Error("witness");
```
