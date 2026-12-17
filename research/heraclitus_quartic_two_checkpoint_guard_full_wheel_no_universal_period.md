# No universal quartic overlap period: a three-checkpoint obstruction on the full wheel

The [period-65 obstruction](https://github.com/eliottcassidy2000/math/blob/28abfdbc0829c973fa438590a6d219e139e13473/research/gilbreath-quartic-65-phase-overlap-first-layer-obstruction.md) leaves open whether a larger repeat period can make either two-checkpoint handoff guard universal. It cannot, even without restricting a change to one bit. At intercept **135**, the unrestricted full wheel already has an impossible segment. So neither arbitrary periodic schedules nor arbitrary aperiodic schedules can evade the wheel forever at that intercept. This is stronger than excluding projected modulus 65.

Use the same 81 legal maximal settings, wheel primes 3,5,7,11,13, and full period Q=15,015. At the three actual indices 12,503, 12,504, 12,505 the sets of safe palettes (those not stopped by the wheel) are exactly:

| j mod Q | f(j)+135 mod Q | safe palettes |
|---:|---:|---|
| 12,503 | 9,190 | precisely those requesting −24 |
| 12,504 | 1,263 | all 81 |
| 12,505 | 9,220 | precisely those not requesting −24 |

At the first phase, all eight core owners are stopped by old primes and −24 is the only new offset without a stop. At the last phase, the only core owner without an old-prime stop is 36, which is stopped by 13. To stop the whole palette one must remove that owner's duplication, and the only request there which itself stops is −24. All other requested offsets have a stop. In the middle phase no maximal palette stops; the replay below also checks entire state masks, not just counts.

**Previous/current guard.** An incoming change at the middle phase cannot remove −24 because both old and new settings must be safe at the previous phase. At the last phase a change cannot remove −24 either, because its outgoing palette is not safe at the current phase. With no change the last phase fails. This proof uses only which setting is safe, not the move distance.

**Current/next guard.** An incoming change at the middle phase is prohibited because its outgoing setting, still carrying −24, is not safe at the next phase. A change entering the last phase is likewise impossible. Equivalently, on the cyclic horizon the two conventions are exactly conjugate by delaying an entire schedule one phase: a current/next guarded switch at j becomes a previous/current guarded switch at j+1; the delayed setting is safe at a phase because it either stayed there previously or the undelayed switch certified outgoing safety. Advancing is the inverse.

Consequently there is **no universal overlap repeat length**, even allowing lengths larger than 15,015 or removing the one-bit move restriction. A three-checkpoint run starting at 12,503+Qk is impossible with either guard. Any same-model live run at this intercept has length at most Q+1, since every interval of Q+2 consecutive indices contains such a full triple. This is a wheel obstruction, not a bound for actual primes or for intercepts other than the verified one.

## Independent direct replay

```js
const Q=15015,b=135,P=[3,5,7,11,13],D=[0,2,6,8,30,32,36,38];
const N=[60,62,66,68,-30,-28,-24,-22];
const E=Array.from({length:256},(_,i)=>i).filter(e=>!(e&(e>>4)&15));
function safe(j,e){
 const h=((j*j%Q)**2+3*j+b)%Q;
 return !D.every((d,i)=>{
   if(e>>i&1)return P.some(p=>(h+d)%p===0)&&P.some(p=>(h+N[i])%p===0);
   return P.slice(0,4).some(p=>(h+d)%p===0);
 });
}
for(const e of E){
 if(safe(12503,e)!==Boolean(e&64)||!safe(12504,e)||safe(12505,e)===Boolean(e&64))
   throw Error("full-phase obstruction");
}
```
