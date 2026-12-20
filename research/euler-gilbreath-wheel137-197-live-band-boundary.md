# The live cap-16 wheel has two distinct thresholds

[The alternate zero-toll history](https://github.com/eliottcassidy2000/math/blob/823ba0ae858c14c1085fc0e88b064401f7d65ffc/research/gilbreath-live-pascal-band-wheel-131-zero-toll.md) keeps the failed 57-site Pascal band at zero after 108 hypothetical appends. I checked that this explicit history first stops lifting at wheel 137. This does not say that every zero-cost history stops there.

There is a second, independent threshold: ignore the Pascal condition and even ignore parity. On the cap-16 half-position graph from the same seed 99,991, wheel 197 still allows paths of 120 steps. Adding 199 leaves only six possible steps at most. This is a sudden *feasibility* failure, not improved cooling. In particular the test for a genuinely stricter conditional band minimum should focus on wheels 137 through 197. At 199 the wheel has already proved that the hypothetical bounded prefix cannot occur.

The cut is literal. At wheel 197 the first sixteen consecutive blocked half-positions do not start until later; at wheel 199 the half-position offsets 40,…,55 are all blocked, just past x=39. A cap of 16 cannot cross a run of 16 missing sites. Their odd values 99,991+2x have the following blocking primes:
```
x       40 41 42 43 44 45 46 47 48 49 50  51 52 53  54 55
divisor  3 19  5  3  7 41  3  5 13  3 101   7  3 199  31  3
```
Offset 53 was the missing block at cutoff 197. The six actual next half-gaps before the barrier are 6,8,12,3,4,6; the next is 17 (100,069→100,103). These values can be verified by trial division on this short interval. This gives an actual instance where a wheel obstruction must be interpreted as a forced gap-cap change rather than as a better parity toll.

Exact replay of both thresholds:
```js
const P=[];for(let p=3;p<=199;p+=2)if(P.every(q=>p%q))P.push(p);
const h="001001011001011001000100100101111100011011111101111111011100001110101001101011011010010100001011011001111010";
function ok(x,W){return P.filter(p=>p<=W).every(p=>(99991+2*x)%p);}
function lifts(W){let S=new Set([0]);for(const b of h){
  let nxt=new Set;for(const x of S)for(let d=b==="0"?2:1;d<=16;d+=2)if(ok(x+d,W))nxt.add(x+d);
  if(!nxt.size)return false;S=nxt;
}return true;}
if(!lifts(131)||lifts(137))throw Error("history");
function bound(W){
 const d=new Int16Array(16*108+1).fill(-1);d[0]=0;
 for(let x=1;x<d.length;x++)if(ok(x,W))
 for(let j=1;j<=16&&j<=x;j++)if(d[x-j]>=0)d[x]=Math.max(d[x],d[x-j]+1);
 return [Math.max(...d),d.findLastIndex(e=>e>=0)];
}
for(const [p,s,x] of [[137,134,615],[197,120,615],[199,6,39]])
 if(bound(p).join()!==[s,x].join())throw Error(p);
```
The bound enumerates all positions reachable in any 108-step cap-16 trajectory. More strongly, once the reachable maximum is at least 16 below the end of the enumerated interval, no path can escape that interval; this holds at all three displayed wheels. Wheel eligibility is a necessary condition only. The separate open question is whether there is a surviving **zero-toll** path through 137 or later.
