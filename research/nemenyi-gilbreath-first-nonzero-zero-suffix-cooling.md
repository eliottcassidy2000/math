# A first-nonzero test for cooling all proper omission compositions

In the [distributed cap-two anchor problem](https://github.com/eliottcassidy2000/math/blob/6d0c764f6cbe4a01fb8cf696a73ff4c9681c5939/research/gilbreath-pure-omission-run-length-tradeoff-distributed-anchors.md), instead of asking whether every exit is already binary, ask whether a common zero suffix on the **driver edge** will eventually make every proper exit binary. This has an exact criterion that branches only along zero exits.

## The zero-suffix dynamics

Fix any positive composition (a_1,...,a_l). After applying its appends to a finite driver edge D, write Y_j for the bottom of the j-th append. Extending D by one trailing zero replaces Y by the vector Z defined from left to right by
```
Z_0=0,  Z_j=|Y_j-Z_(j-1)|.
```
The extra old-edge coordinate is folded through the new column of each successive layer, so Z uses the **updated** preceding coordinate. This is not a simultaneous nearest-neighbor update.

Trailing zeros eventually make all exits binary **iff the first nonzero entry of Y is 1 or Y is identically zero**. Indeed, everything before that first nonzero remains 0 and that entry stays fixed. Thus a first positive value larger than 1 cannot cool. If the first positive value is 1, treat it as position 0 of the remaining suffix. It drives position 1 with a constant one. Once positions 0 through a−1 are binary, a run of a consecutive zeros at position a−1 would force a zero at position 0: use the backward relation `Z_j XOR Y_j = Z_(j-1)` repeatedly on the time interval. So a binary predecessor of position a supplies a 1 at least once every a columns. Every time it supplies a 1 while position a is larger than 1, that value decreases by one. Once binary it stays binary. If the original vector has maximum M≥1, no subsequent coordinate can exceed M, by the update formula; hence at most (M−1)l(l−1)/2 columns suffice for the whole tape.

For an entire bank of proper compositions, start at the empty composition and extend a branch **only when the latest exit is zero**. Reject if there is a first positive exit above 1. A first exit of 1 certifies that branch and all its descendants for eventual cooling. This test is necessary and sufficient, not merely a one-spike check. For the cap-two anchor with total appended budget k+1, M≤k, l≤k+1 gives a common padding bound (k−1)k(k+1)/2. That bound is not asserted sharp. The full one-part merge is not in the tested bank, and its exit 2 is unchanged by any zero suffix.

Padding here is on the old **right edge**, not zero raw half-gaps. For even k, round the padded length up to a power of two to retain the cap-two inverse realization: reverse adjacent pairs of binary entries by XOR; at the head use abs difference when head and next differ, and use their sum when equal. The head always stays in {1,2}; the parity of the first raw half-gap is the sum of the edge parities by Lucas at power-of-two length. That sum is k−3 modulo two, so the first raw gap is 1. All subsequent old exits remain binary because after the first comparison all entries away from the head are already binary. The result is a synthetic positive half-gap tape, not a consecutive-prime realization.

## Checks and witnesses

* At order eight, the length-16 edge with ones at 1,2,3,4,15 and head 2 fails at composition (2,7), with exit list (1,2). Every proper composition cools after at most **one** trailing zero. Of course a length-32 edge can be used to realize it by the power-of-two inverse.
* At order 24, a length-64 seed with ones listed in the replay below passes after checking **60,915** zero-tree branches, versus 2^24−1 full proper compositions. The theorem certifies some padded anchor but does not give the minimum padding for this seed.
* Direct finite-state simulation agrees with the first-nonzero criterion on all 488,280 initial vectors with width 1–8 and entries 0–4.

```js
const step=(Y)=>{let u=0;return Y.map(v=>u=Math.abs(v-u))};
function predict(Y){const j=Y.findIndex(Boolean);return j<0||Y[j]===1;}
function simulate(Y){let seen=new Set(),i=0;for(;;){if(Y.every(v=>v<=1))return i;let k=Y.join();if(seen.has(k))return -1;seen.add(k);Y=step(Y);i++;}}
let checked=0, maxima=[];
for(let n=1;n<=8;n++){let peak=[0,[]];for(let k=0;k<5**n;k++){let Y=Array.from({length:n},(_,i)=>Math.floor(k/5**i)%5);let t=simulate(Y);if((t>=0)!==predict(Y))throw Error(Y);if(t>peak[0])peak=[t,Y];checked++;}maxima.push(peak)}
console.log({checked,maxima});
const E=Array(64).fill(0); E[0]=2;
for(const x of [4,5,9,11,13,14,17,18,24,31,33,37,40,50,52,55,56,60,61,62,63])E[x]=1;
function test(E,k){let count=0;
 function go(d,r){for(let b=1;b<=Math.min(k,r);b++){
  count++;let x=b,v=[x];for(const z of d)v.push(x=Math.abs(x-z));
  if(x>1||(x===0&&b<r&&!go(v,r-b)))return false;
 }return true;}
 return [go(E,k+1),count];
}
if(test(E,24).join()!=="true,60915")throw Error("order 24");
function all(E,k){
 let max=0;
 function go(d,r,Y){for(let b=1;b<=Math.min(k,r);b++){
  let x=b,v=[x];for(const z of d)v.push(x=Math.abs(x-z));
  const Z=Y.concat(x);max=Math.max(max,simulate(Z));
  if(simulate(Z)<0)throw Error("stall");
  if(b<r)go(v,r-b,Z);
 }}
 go(E,k+1,[]);return max;
}
const A=[2,1,1,1,1,0,0,0,0,0,0,0,0,0,0,1];
if(all(A,8)!==1||all(A.concat(0),8)!==0)throw Error("order 8");
```
