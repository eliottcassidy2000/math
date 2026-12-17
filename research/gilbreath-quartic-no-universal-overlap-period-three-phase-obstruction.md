# No universal two-checkpoint handoff period: a three-phase obstruction at intercept 135

With actual one-bit request additions/removals, the [unguarded universal period is 65](https://github.com/eliottcassidy2000/each-problem/blob/432e3ffc57d43b4f5a2c2e134155f889832bdc04/gilbreath/quartic-alias-physical-one-bit-period-65.md). The [overlap obstruction on that projection](https://github.com/eliottcassidy2000/math/blob/28abfdbc0829c973fa438590a6d219e139e13473/research/gilbreath-quartic-65-phase-overlap-first-layer-obstruction.md) leaves other periods open. In fact **there is no universal period with either two-checkpoint handoff guard**. At b=135 even an aperiodic palette path cannot cross three consecutive checkpoints. No projection, exhaustive period search, or assumption about returning to the same state is needed.

Use the [eight-core palette rule](https://github.com/eliottcassidy2000/math/blob/deb4b6d11e381fd53c96c1d680450f42717969fa/research/gilbreath-quartic-eight-core-four-conflict-alias-switch.md). A request e_i leaves owner i unduplicated; otherwise its owner must be killed by a base prime 3,5,7,11, not just 13. A stop occurs when every owner and requested offset is killed. With s=j^4+3j+b mod 15015, the following is the full local status (requests are among the 81 legal palettes):

| j | s | Safe palette condition | Count |
|---:|---:|---|---:|
| 12503 | 9190 | Must request −24 | 27 |
| 12504 | 1263 | Any palette | 81 |
| 12505 | 9220 | Must not request −24 | 54 |

At 9190 every original owner is killed in the base wheel. Every extra offset except −24 is killed by the full wheel; hence the only way to avoid a stop is to request −24. At 1263 the original offsets 8 and 38 are both missed so no palette stops. At 9220 all original owners except 36 are killed by the base wheel; 36 is killed only by 13. If −24 is requested, that owner is unduplicated, −24 is killed by 11, and the opposite +66 cannot be in the palette. All other possible requested offsets are killed. This forces a stop when −24 is requested and only then.

The −24 request bit must therefore drop either upon entering 12504 or upon entering 12505. For **previous + current**, the first choice fails because the new palette would retroactively have to clear checkpoint 12503; the second fails because the old palette would have to clear 12505. For **current + next**, the first choice already requires the old palette to clear 12505, and the second includes that same checkpoint. Both choices fail. Each adjacent pair individually allows a hold, so the obstructing interval uses the shared middle phase. The reachable counts are 27→27→0 for either guard.

This also excludes every stronger contiguous handoff guard containing the first new checkpoint, since it contains one of the two short guards. The argument does not rule out schedules at favorable intercepts (including the [period-21 width-eight example](https://github.com/eliottcassidy2000/math/blob/beb4470f02b9c80d7714391fd890e02146e55000/research/gilbreath-quartic-two-palette-sharp-handoff-gap-law.md)), or an entirely different prime-gap model. It is a local modular obstruction, not a bound for actual consecutive primes.

## Standalone replay

```js
const P=[3,5,7,11,13],D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],Q=15015;
const E=Array.from({length:256},(_,e)=>e).filter(e=>!(e&(e>>4)&15));
const safe=(j,e)=>{
 const s=((j*j%Q)**2+3*j+135)%Q;
 const kill=(d,ps)=>ps.some(p=>(s+d)%p===0);
 return !D.every((d,i)=>(e>>i&1)?kill(d,P)&&kill(N[i],P):kill(d,P.slice(0,4)));
};
const A=[12503,12504,12505].map(j=>E.filter(e=>safe(j,e)));
if(A[0].length!==27||A[1].length!==81||A[2].length!==54||
 A[0].some(e=>!(e&64))||A[2].some(e=>e&64))throw Error("local certificate");
for(const h of [0,1]){
 let R=A[0];
 for(let j=12504;j<=12505;j++){
  R=E.filter(e=>safe(j,e)&&R.some(f=>{
   if(e===f)return true;
   const d=e^f;if(d&(d-1))return false;
   return [j-h,j+1-h].every(p=>safe(p,e)&&safe(p,f));
  }));
  if(R.length!==(j===12504?27:0))throw Error("guard frontier");
 }
}
```
