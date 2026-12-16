# Logarithmic cut pruning for exact ordered one-lie budgets

On the constructed consecutive Collatz rail banks with three physical cells per cut, **1,024 scales need exactly 16 adaptive reads**, both to determine the class and to locate the whole board. The fixed bank needs 6,141. The [19-read checkpoint optimum](https://github.com/eliottcassidy2000/math/blob/e4ed8b74923b463fdd701bd928c70a42eee5ea47/research/collatz-narrow-three-copy-exact-checkpoint-schedules-1024.md) is only an optimum within that policy family. There is an independent [full-order sixteen-read certificate](https://github.com/eliottcassidy2000/math/blob/7c0d1c13a9afd23c36bc0b6f0892d91e056dd739/research/collatz-consecutive-rails-1024-exact-sixteen-full-location.md).

Extending the [three-length recurrence](https://github.com/eliottcassidy2000/math/blob/1aaf657b36b3a79f18c81df78fd93ed8ba4eac71/research/collatz-threshold-parity-first-gap-and-three-copy-logarithmic-crop.md) with monotone cut selection gives the following capacities. Any even number of boards corresponds to half as many literal scales.

| Depth | Locate board | Decide class |
|---:|---:|---:|
| 12 | 268 | 272 |
| 13 | 500 | 510 |
| 14 | 944 | 962 |
| 15 | 1788 | 1820 |
| 16 | 3389 | 3445 |
| 17 | 6444 | 6548 |
| 18 | 12286 | 12472 |

For example, at 1,695 scales, class decision takes 16 and full location 17. At depth 18 the class-only advantage has grown to 186 boards. These are finite capacities, not an asymptotic estimate or a Collatz descent result.

## Pruning the cuts

Use lengths (l,a,r) for the consecutive spent-left, honest, and spent-right ranges.

* Inside the honest range, choose x between 1 and a−1. The left branch retains a fixed support of length l+a as x increases, but its honest interval grows. Thus it can only get harder: changing a board from spent to honest grants the adversary another possible lie without altering the true threshold responses. The right branch over its fixed support only gets easier. **Binary-search the rightmost cut the left branch can afford**, then check the right branch at just that cut.
* An exterior cut through t candidates in the left spent range leaves (l−t,a,r) on one branch, which only gets easier as t grows. On the other branch the lie is spent. Its two surviving blocks have lengths t and a, separated by l−t omitted candidates. The remaining task is to distinguish t+a candidates for location, or t+a−[(l−t) odd] runs for class. The latter uses the fact that the adjoining endpoint classes match exactly for an odd gap. Both counts are nondecreasing in t, so **only the largest t whose spent branch fits is relevant**. Reflect for the other exterior.

Hence each state takes O(log(a+1)) recursive cut tests rather than scanning all l+a+r cuts. A constant comparison can be omitted by feeding its known true value; this retains correctness on every feasible board. The three lengths suffice whenever the honest interval is nonempty because one can enlarge it left or right only by removing the strongest received lower or upper constraint.

## Safe transcript pruning

In depth d there are a(d+1)+l+r candidate scenarios after padding an abstract tree to d comparisons; each honest candidate contributes its honest suffix and d distinct one-lie suffixes, each spent candidate contributes just its truthful suffix. This is the full-location weight bound. For class, all a honest suffixes require singleton slots. To see this, if an honest-board suffix shares its leaf with a spent board, both match the full response word and every intermediate board does too. If it shares with another initially honest board, at most one comparison separates them, so an intervening opposite class also fits within one lie (the honest interval contains it).

There can be at most two surviving boards at any class leaf. Indeed two spent boards share the response word, so every intermediate board would survive, including an opposite class. If three surviving boards were all initially honest, each same-class pair of consecutive survivors needs at least two separating queries: with at most one, an intermediate opposite-class honest board would fit. The extrema would then disagree in at least four comparisons, impossible with one lie each. Finally if there are two initially honest boards plus a spent one, the spent board lies outside the honest interval. Its suffix is truthful, so at most one cut separates it from either honest board. But there are already two separating the honest pair; threshold distances add along the line. Thus depth d for class requires a + ceil((ad+l+r)/2) <= 2^d.

The literal three-copy bank and majority cache [supply both strategies on both rails](https://github.com/eliottcassidy2000/math/blob/1a8e901fd655b2e12a32cbbb1c161fad009aeb3f/research/collatz-consecutive-rail-exact-one-lie-threshold-budgets.md#exactly-three-physical-copies-per-cut-suffice). These are exceptional constructed starts, not a locator on generic rail starts. The [checkpoint aperture index](https://github.com/eliottcassidy2000/abstract-structures/commit/8487bfa713eb20ef9731bb02bde41e6277b45e1e) records the difference between physical copies and decoder design.

## Replay (JavaScript)

```js
const solver=(N,mode)=>{
let states=0,F=new Map;
function can(l,a,r,d){
 if(l>r)[l,r]=[r,l];if(l+a+r<=1)return true;
 const t=2**(d-1);
 if(!d||(mode===0?a*(d+1)+l+r:a+Math.ceil((a*d+l+r)/2))>2*t)return false;
 const key=((d*(N+1)+l)*(N+1)+a)*(N+1)+r;
 if(F.has(key))return F.get(key);states++;
 let yes=false;
 for(const [u,v] of [[l,r],[r,l]]){
   let x=Math.min(u,t-a+mode);
   if(mode&&x>0&&x+a-((u-x)&1)>t)x--;
   if(x>0&&can(u-x,a,v,d-1)){yes=true;break;}
 }
 if(!yes&&a>=2){
    let lo=0,hi=a;
    while(hi-lo>1){let h=(hi+lo)>>1;if(can(l,h,a-h,d-1))lo=h;else hi=h;}
    if(lo>0&&can(lo,a-lo,r,d-1))yes=true;
 }
 F.set(key,yes);return yes;
}
return {can:(d,n)=>can(0,n,0,d),states:()=>states}
};
const S=[solver(20000,0),solver(20000,1)];
for(let d=12;d<=18;d++){
 const row=S.map((s,k)=>{
  let l=0,r=Math.floor(2**d/(k===0?d+1:1+d/2))+1;
  while(r-l>1){const m=(l+r)>>1;if(s.can(d,m))l=m;else r=m;}
  return l;
 });
 console.log(d,row);
}
```
