# Unknown calibration period: a sharp Gilbreath read horizon without synchronizing the clocks

**PROVED in the three-width calibration model.** The [equal-period horizon](https://github.com/eliottcassidy2000/math/blob/e2952b87a266aed41ad5ad7d08cff2369457eb9c/research/gilbreath-105-calibration-first-detectable-value-and-noisy-horizon.md) assumes both normalized families use the same period d. Now the black box is promised either (A) a normalized shared-start calibration admitting some background period 105k with 1≤k≤K, or (B) a normalized separate-start calibration admitting *any* period divisible by 105. Use the original minimum exception sets; a background need not have least period equal to its advertised period. With at most t wrong answers and e marked erasures, and no rereads, the exact least maximal input is

`12 + 105 K (2t+e+1)`.

For clean answers at that earliest horizon the exact query budget is **ceil(K/2)**, even with feedback. If only one clean query is allowed, the earliest possible input is **12 + 105 lcm(1,…,K)**. These are half-gap values fed to a calibration, not locations in a prime tape. No finite horizon works when the shared period is unbounded.

The [exact versus noisy trace atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md) distinguishes errors after reading from faults to the underlying cell. Here the read itself is reliable except for the stated report errors. No coupling between prime windows is asserted.

## 1. The separate model is zero on the entire nonliteral 12-lane

Use the following width-13 pair, a distinct free-tail version of the [separate-start exception witness](https://github.com/eliottcassidy2000/math/blob/d51f25947600ed3fb336a9585ada174c182d74ce/research/gilbreath-fourgram-period-exception-frontier-shared-vs-separate.md):

```
1,2,4,8,10,8,10,8,x,10,8,10,t
1,2,4,8,10,8,x,10,8,10,8,10,t
```

The formal four-gram records match. Their prefixes through slot 12 first fail at depths 8 and 6 for all sufficiently large x, regardless of t. The queried values are x and 8, and normalized input 8 is one. For each of primes 3,5,7 check x≡12, and for 11,13 check *every* x residue: the code exhibits an available common t residue for both individually admissible windows. For primes at least 17 the windows have only 14 sites each. CRT lets us pick t, and pump x unboundedly in any prescribed background class in the lane. Thus for *every* B period, B(x)=0 whenever x>12 and x≡12 mod105. At literal 12 the model still reads one. Fixing the final t to x is inadequate for this claim: it creates the exceptional mod-11 residue 3 unnecessarily.

## 2. Horizon and query budget

Write q=2t+e+1. On the lane probe indices j≥1 by querying x=12+105j. Every A with period 105k returns one at positive multiples of k, while B returns zero throughout that lane. Reading j=1,…,qK ensures at least q forced disagreements for every k≤K. Accept A when more than t unerased ones are reported. The matching lower bound is a single hard pair: lift a feasible period-105 B to period 105K, flip its 12 class, and remove its literal exception at 12 using the [one-flip upgrade](https://github.com/eliottcassidy2000/math/blob/6548f8a30740d875deec799a864e4d9407165383/research/gilbreath-common-calibration-shared-to-separate-distance-enumerator.md). The two actual functions agree except exactly at j=K,2K,… . Before qK, erase up to e disagreeing sites and split the remaining disagreements between the two truth assignments with at most t errors each. This common transcript also blocks adaptive queries.

For the clean query count at earliest horizon K, read every integer j with K/2<j≤K. Every k≤K divides some member of this interval (take its largest multiple at most K). Each of the ceil(K/2) individual indices is necessary on the B transcript: for k=j in the top interval, its nearest A_k has no other available difference. With one unrestricted clean query the same closest-pair lower bound forces j to be divisible by every k≤K; the least such value is the lcm, and part 1 supplies the matching upper bound. If K is unbounded, the closest pair can always place its first disagreement outside any finite set of queried inputs.

## Replay of the new free-tail mask

```js
const a=[1,2,4,8,10,8,10,8,'x',10,8,10,'t'];
const b=[1,2,4,8,10,8,'x',10,8,10,8,10,'t'];
const record=w=>JSON.stringify([w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join(':')).sort()]);
function depth(w){
 let z=w.slice(0,-1).map(v=>v==='x'?[1,0]:[0,v]),d=0;
 while(z.length&&z[0][0]===0&&z[0][1]===1){
  z=z.slice(1).map(([m,c],i)=>[m-z[i][0],c-z[i][1]]).map(([m,c])=>m<0||m===0&&c<0?[-m,-c]:[m,c]);
  d++;
 }return d;
}
function nr(w,p,x,t){
 let a=0,V=new Set([0]);for(const v of w){a=(a+(v==='x'?x:v==='t'?t:v))%p;V.add(a)}
 return V.size;
}
if(record(a)!==record(b)||depth(a)!==8||depth(b)!==6)throw Error('tapes');
for(const p of [3,5,7,11,13]){
 const X=p<=7?[12%p]:[...Array(p).keys()];
 for(const x of X)
  if(![...Array(p).keys()].some(t=>nr(a,p,x,t)<p&&nr(b,p,x,t)<p))throw Error('tail');
}
```
