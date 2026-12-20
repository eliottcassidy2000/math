# One crossing suffices when both Pascal windows are available

On the original lower-triangular four-toggle clock, the full raw windows 1–4 and 9–12 suffice in **six fresh adaptive XORs with one wrong report**, with only **one cross-window pool per branch**. The minimum worst-case incidence at one crossing is **13**: allowing all 255 pools at budget 12 fails and maximum fan-in **four**. This uses no raw coordinate 5–8. It contrasts with [Heraclitus’s two-crossing result](./heraclitus-gilbreath-pascal-two-window-pooled-feedback-sharp-seven.md) on a one-site right shore: that shore has only one right-local probe catching a deletion at raw site 12. Here the available local repairs include `3072={11,12}` and `2816={9,10,12}` (though the optimized tree below uses `3072`). The [separated-window lower bound](./weil-gilbreath-disjoint-window-even-code-obstruction.md) rules out zero crossings in six. Thus **one** is sharp on the two full windows.

The fan-in-four control is sharp for one crossing at 13 incidences: allowing all singletons, pairs and triples on the same eight sites gives no six-read tree. At these same incidence and fan-in-three caps even two crossings fail. In fact the full-bank replay at six attempts, unrestricted crossings and all 92 singleton/pair/triple masks fails: at least one of the four omitted middle sites is necessary to achieve fan-in three. Site 5 suffices by [Hadamard's tree](./hadamard-gilbreath-pascal-six-distinct-global-fanin-three.md).

## Explicit tree

Each node is [raw bitmask, normalized-0 child, normalized-1 child]. The raw displacement for a toggle tape d is P(d xor 2062), i.e. the original lower-triangular Pascal map applied to the displacement. Bit 0 in a pool mask is raw site 1. Direct replay checked all 2,100 tape/error placements, including no error, and attained the worst-case vector (6 attempts, 13 incidences, 1 crossing, 4 fan-in).

```js
[3,[15,[2048,[2056,[4,"good",[5,"good","bad"]],[8,[3072,"good","bad"],"bad"]],[4,[3072,[3080,"good","bad"],"bad"],"bad"]],[4,[11,[12,[2048,"good","bad"],"bad"],"bad"],"bad"]],[2,[5,[10,[2048,[2061,"good","bad"],"bad"],"bad"],"bad"],"bad"]]
```

For the lower replay, track (candidate masks using at most one/zero lies, unused masks, remaining queries, incidence and crossing credits), deducting a crossing precisely when the query has nonempty intersection with both physical windows. Zero extra queries can only decide a state that already excludes the good tape or all bad tapes. A query agreeing on all feasible candidates can be skipped, and if the remaining attempt/incidence cap is at most the sum of the remaining lie budgets of the marked tape and a bad rival, the two can split every disagreement and cannot be distinguished.

```js

const p=x=>{let s=0;while(x){x&=x-1;s++}return s;};
const transform=x=>{let a=0;for(let i=0;i<12;i++){let y=0;for(let j=i;;j=(j-1)&i){y^=x>>j&1;if(!j)break}a|=y<<i}return a;};
const actual=(1<<1)|(1<<2)|(1<<3)|(1<<11);
const x=[0];for(let z=0;z<4096;z++)if(p(z)<4)x.push(transform(z^actual));
const ALL=(1n<<BigInt(x.length))-1n;
function calc(qs,n,C0,W0){const cross=q=>Number(!!(q&15)&&!!(q&3840));
 let inc=qs.map(q=>x.reduce((a,v,i)=>a|(BigInt(p(q&v)%2)<<BigInt(i)),0n)),seen=new Map();
 function f(B,C,U,n,W,K){
  if(!(B&1n)||!(B&~1n))return true;
  if(Math.min(n,W)<=Number(!!(C&1n))+Number(!!(C&~1n)))return false; n=Math.min(n,W);
  let k=[B,C,U,n,W,K].join('/');
  if(seen.has(k))return seen.get(k)>=0;
  for(let i=0;i<qs.length;i++)if(!(U>>BigInt(i)&1n)){
   const m=inc[i];if((B&m)===0n)continue;const a=ALL^m,u=U|(1n<<BigInt(i)),w=p(qs[i]);const ct=cross(qs[i]);if(w>W||ct>K)continue;
   if(f((B&a)|(C&m),C&a,u,n-1,W-w,K-ct)&&f((B&m)|(C&a),C&m,u,n-1,W-w,K-ct)){seen.set(k,i);return true}
  }
  seen.set(k,-1);return false;
 }
 const W=W0;if(f(ALL,ALL,0n,n,W,C0)){
  function tree(B,C,U,n,W,K){if(!(B&1n)||!(B&~1n))return B&1n?"good":"bad";n=Math.min(n,W);let i=seen.get([B,C,U,n,W,K].join('/'));if(i===undefined)throw Error('tree');let m=inc[i],a=ALL^m,u=U|(1n<<BigInt(i)),w=p(qs[i]),ct=cross(qs[i]);return [qs[i],tree((B&a)|(C&m),C&a,u,n-1,W-w,K-ct),tree((B&m)|(C&a),C&m,u,n-1,W-w,K-ct)]}
  return {n,W,visited:seen.size,tree:tree(ALL,ALL,0n,n,W,C0)};
 }
 return {failed:true,visited:seen.size};
}

const rawBank=Array.from({length:255},(_,i)=>i+1).map(i=>(i&15)|((i&240)<<4));
for (const [k,h,w,yes] of [[1,8,12,false],[1,3,13,false],[2,3,13,false],[1,4,13,true],[6,3,18,false]]) {
 const out=calc(rawBank.filter(q=>p(q)<=h),6,k,w);
 if(Boolean(out.n)!==yes)throw Error("crossing frontier");
}
```

This is a parity diagnostic for the finite measured plateau, not a result about infinite prime gaps.

## Minimal inventory for one crossing

The displayed tree actually stays on **{1,2,3,4,11,12}**. Replace 11 by 10 and another tree attains the same full budget. Replacing it by 9 fails at six attempts, even lifting incidence and fan-in bounds. With only one right-side raw site, the terminal-only rival needs three distinct polls of raw 12 to defeat one lie, and at most one is local to the singleton shore, so one crossing is impossible. At the other end, none of the 35 five-site inventories in the two windows containing site 12 can certify in six attempts with one crossing, even when incidence and fan-in are unrestricted. Omitting site 12 loses the terminal-only rival; smaller inventories can be padded to five. Thus six raw sites are necessary and sufficient under the single-crossing budget. On the balanced four-left/two-right split, **10 or 11** is exactly the allowable companion of 12. This is an inventory result within the original two full windows.

Replay by appending to the standalone code above:

```js
const small=raw=>rawBank.filter(q=>(q&raw)===q);
for(const raw of rawBank.filter(q=>p(q)===5&&(q&2048)))
 if(calc(small(raw),6,1,48).n)throw Error("five-site counterexample");
for(const j of [8,9,10]) {
 const raw=15|2048|(1<<j);
 if(Boolean(calc(small(raw),6,1,48).n)!==(j!==8))
  throw Error("right-shore classification");
 if(j!==8&&!calc(small(raw).filter(q=>p(q)<=4),6,1,13).n)
  throw Error("sharp budget");
}
```
