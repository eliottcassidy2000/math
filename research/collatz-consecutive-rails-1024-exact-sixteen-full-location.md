# Sixteen reads locate all 2,048 boards on a literal 1,024-scale bank

For the consecutive signed [Collatz merger rails with physical threshold cells](https://github.com/eliottcassidy2000/math/blob/4b797375db04d99178d9c743646e6e7c72885af1/research/collatz-consecutive-merger-rail-factored-threshold-locators.md), the exact one-lie budget to identify the **full order** among 2,048 boards is **16 adaptive reads** on the chosen narrow crops. This breaks the [19-read fixed-checkpoint optimum](https://github.com/eliottcassidy2000/math/blob/e4ed8b74923b463fdd701bd928c70a42eee5ea47/research/collatz-narrow-three-copy-exact-checkpoint-schedules-1024.md) by not rolling back to a checkpoint: all surviving intervals stay live. The [majority-cache theorem](https://github.com/eliottcassidy2000/math/blob/1a8e901fd655b2e12a32cbbb1c161fad009aeb3f/research/collatz-consecutive-rail-exact-one-lie-threshold-budgets.md#exactly-three-physical-copies-per-cut-suffice) makes it a physical no-reread policy on the same three-copy bank. This is an order-reconstruction result, not a descent claim.

## Why the perfect 15-read budget fails

The sphere bound for full location is (N(d+1)\le 2^d): each of (N) boards induces one distinct length-d transcript for no lie or a lie at any specified read. If (N=2048), (d=15) saturates. At every internal node the two child weights must therefore be equal, where with t reads left the weight is (t+1) times the honest count plus the count with the lie already spent. The first threshold must be the midpoint. By reflection, one child consists of an honest interval of length 1024 followed by an already-lied interval of length 1024. Its next threshold must send weight 8192 to each child. A cut after k places inside the honest interval sends weight 1024+13k to the left child, never 8192. A cut in the remaining interval sends at least 14336. Contradiction.

The same two-read obstruction excludes every perfect sphere equality with (d=2^j-1\ge7), (N=2^{d-j}), for threshold questions. Indeed equality forces (k=N(d-1)/(4(d-2))) on the second read; the odd divisor (d-2>1) divides neither a power of two nor (d-1). This only excludes perfection; it does not prove all such banks need just one extra read.

## Compact constructive search

After an initial transcript with a live honest interval, let l,a,r be the lengths of the already-lied left flank, the honest interval, and the already-lied right flank. These three intervals are consecutive: outside the honest interval the inconsistency count is monotone away from it. A threshold inside the honest interval after k honest positions yields child states (l,k,a−k) and (k,a−k,r). A threshold taking only p positions of the left flank yields an honest-empty child of size a+p and the other child (l−p,a,r). The right-flank case is the reflection. Once the honest interval empties, the lie is known to be spent and ordinary binary search locates the board even when survivors lie in disjoint blocks. The executable recursion selects an actual comparison at every state; it explores both answers and discards branches only if the sphere weight exceeds their remaining capacity. At 2,048 boards it stores only 422 nontrivial decisions and failures, including the 15-read obstruction.

```js
function fullLocation(N, cap=22) {
 const memo=new Map();
 function can(l,a,r,t) {
  if(!a)return l+r<=2**t;
  if(a+l+r<=1)return true;
  const W=(t+1)*a+l+r;
  if(!t||W>2**t)return false;
  if(l>r)[l,r]=[r,l];
  const key=((l*(N+1)+a)*(N+1)+r)*(cap+1)+t;
  if(memo.has(key))return memo.get(key);
  const child=[];
  for(let p=1;p<l+a+r;p++){
   let x,y;
   if(p<=l){x=[a+p,0,0];y=[l-p,a,r];}
   else if(p>=l+a){const j=p-l-a;x=[l,a,j];y=[a+r-j,0,0];}
   else{const k=p-l;x=[l,k,a-k];y=[k,a-k,r];}
   const w=x[0]+t*x[1]+x[2],v=2**(t-1);
   if(w<=v&&W-w<=v)child.push([Math.abs(2*w-W),p,x,y]);
  }
  child.sort((a,b)=>a[0]-b[0]);
  for(const [,p,x,y] of child)if(can(...x,t-1)&&can(...y,t-1)){memo.set(key,p);return true;}
  memo.set(key,0);return false;
 }
 let tests=[];
 for(let t=0;t<=cap;t++){let ok=can(0,N,0,t);if(ok){return [t,memo.size, tests];}if(2**t>=(t+1)*N)tests.push(t);}
 return [null,memo.size,tests];
}
const ns=[32,64,128,256,512,1024,2048,4096,8192];
const want=[9,10,11,12,14,15,16,17,18];
for(let i=0;i<ns.length;i++)if(fullLocation(ns[i])[0]!==want[i])throw Error(ns[i]);
```
