# The isolated parity pulse costs more than its terminal run

A visible flag is a descending adjacent comparison whose absolute difference is odd. Let D=2^r and start with a nonnegative integer row of 2D−1 entries, odd only in the middle. Require no visible flags in the first D−1 rounds. Measure the height by the original row's range; subtracting its minimum changes no subsequent difference and, if needed, the argument below can use the original row minimum as the translation before bounding all folded rows in [0,B]. For the minimum-height statements, a centered odd pulse is required in the original row.

The [odd-run argument](https://github.com/eliottcassidy2000/math/blob/f9b4b13c459deb2ef4abf5e00fa711a74999d665/research/gilbreath-odd-run-sawtooth-and-isolated-cone-flag-budget.md) gives B≥D. In fact **B≥D+1 for all D≥8**. The thresholds for D=2,4,8 are **2,4,14**, and at D=16 the exact inverse search excludes B≤23 (not a sharpness claim). This concerns a synthetic lone *parity seed*, not the minimum height of a lone *comparison flag*, nor a statement about the leading column of the prime array.

## Three inverse layers exclude equality

At time D−1 the parity row is all ones, by the mod-two Pascal rule. To avoid descents, the preceding row of length D+1 is strictly increasing with odd increments; all folded rows lie in [0,B] because absolute differencing never increases height. If B=D the row must be (0,1,…,D).

Going one layer backward, odd prescribed differences can only be upward steps. The last step has length D and is preceded by an upward step of length D−1; the only possibility is to step up to D and then down to zero. Working backward then forces the seven-entry tail
```
3, D−2, 2, D−1, 1, D, 0.
```
For example, from 1 the preceding length D−2 can only have come from D−1; the preceding length D−3 is odd and upward. The next even length D−4 must descend to 2 because D≥8. The same rule applied to the displayed tail forces the next inverse tail
```
D−3, D, 2, 0, D−1, D, 0, 0.
```
But no third inverse can contain the prescribed steps (D,2,0,D−1,D): length-D steps have endpoints 0 and D, whereas the intervening three steps would have net change D−3 or D+1, neither of which can connect those endpoints. There is room for these three backward layers at every D≥8. Thus the terminal-run saturation does not survive across rows.

## Exact finite thresholds

At a trial bound B the entire penultimate row has positive odd increments in [0,B]. Enumerate it; then enumerate each possible parent as a walk with upward steps compulsory for every odd edge length, upward or downward for every even nonzero length, and only one option for length zero. Its first vertex may be any integer in [0,B]. This enumeration includes any translated seed of range at most B: folded rows do not change under a translation of the seed, and the odd-edge sign condition depends only on the differences. At the original seed row, flipping all seed parities by translation leaves its difference array untouched. The last odd row by itself does not determine the original parity because the difference map from length 2D−1 to D is not injective. The replay explicitly checks seed parity in the upper-bound witnesses.

Witnesses of heights 2, 4, 14:
```
0 1 2
0 2 0 3 4 0 0
6 6 10 0 0 4 0 11 14 2 2 2 4 12 4
```
All have only the central parity odd and final row all ones. The replay uses the larger class for exclusions (it deliberately imposes *no* seed parity test during backward enumeration) and checks the required pulse on every upper-bound witness independently. Because the constraints relax monotonically in B, it suffices to exclude caps 13 at D=8 and 23 at D=16.

The distinction between a marked endpoint and a genuine interior preimage is also central to the [cap-three delay construction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-cap-three-single-contact-dyadic-delay.md). The present obstruction concerns successive preimages, not just the signed budget on a single row.

## Replay (JavaScript)

```js
function solve(D,B,limit=1e7){
let calls=0,max=0,timeout=false; const N=2*D-1;
function desc(a){calls++;max=Math.max(max,a.length);if(calls>limit){timeout=true;return;}
 if(a.length===N)return [a];
 const buf=[];
 function scan(j){if(timeout)return;
  if(j===a.length){const c=desc(buf.slice());if(c)return c.concat([a]);return;}
  const b=buf[j],v=a[j];
  if(b+v<=B){buf[j+1]=b+v;const c=scan(j+1);if(c)return c;}
  if(v&&!(v%2)&&b-v>=0){buf[j+1]=b-v;const c=scan(j+1);if(c)return c;}
 }
 for(let x=0;x<=B&&!timeout;x++){buf[0]=x;const c=scan(0);if(c)return c;}
}
function start(a,k){
 if(timeout)return;
 if(a.length===D+1)return desc(a);
 for(let x=k;x<=B-(D-a.length);x+=2){const z=start(a.concat([x]),x+1);if(z)return z;}
}
const z=start([],0)||start([],1);
return {D,B,z,calls,max,timeout};
}

for(const [D,B] of [[8,13],[16,23]]) {
 const r=solve(D,B);
 if(r.timeout||r.z)throw Error("exclusion failed");
 console.log(D,B,r.calls);
}
for(const a of [[0,1,2],[0,2,0,3,4,0,0],[6,6,10,0,0,4,0,11,14,2,2,2,4,12,4]]) {
 let row=a, D=(a.length+1)/2;
 if(a.some((x,i)=>(x&1)!==+(i===D-1)))throw Error("not a pulse");
 for(let t=1;t<D;t++) row=row.slice(1).map((x,i)=>{
   const d=x-row[i];if(d<0 && (d&1))throw Error("visible flag");return Math.abs(d);
 });
 if(row.some(x=>x!==1))throw Error("not unit terminal run");
}
```
