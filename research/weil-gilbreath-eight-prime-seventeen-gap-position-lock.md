# Seventeen exact gaps lock the position in the eight-prime wheel

On the finite [eight-prime row-174 fixture](https://github.com/eliottcassidy2000/math/blob/8f1104324e219c1c00a11b5f28012a0d5bfa43cf/research/erdos-gilbreath-eight-optimal-primes-zero-delay-row174.md), two forward-reachable paths at different positions can share an aligned exact half-gap word of length at most **sixteen**. Therefore **seventeen** exact half-gaps at named layers uniquely determine their absolute starting position in this wheel, without giving that position to the observer. Sixteen is attained even when the upper path must pass the extra test 151. This concerns an auxiliary read of *exact gaps*: it does not assert that their original coarse bands alone determine the position.

The pair is at the same layer and remains at fixed nonzero positional offset while it uses the same half-gap choices. All allowed nonzero offsets in the replay are multiples of four. Maximum common word lengths by absolute offset are:
```
offset   4   8  12  16  20  24  28  32  36
length  12   8  16   5   6   8   3   2   1
```
An attaining pair reaches positions 28,131,167 and 28,131,179 at layer 1,749,083.

## Pair recurrence

Track both forward-reachable position sets with the same bands. At layer j, for every unequal pair (p,q), its maximum aligned common suffix length is zero or one plus the maximum among its predecessors (p−2a,q−2a), where a ranges over the one or two values in the jth band. If a predecessor pair is absent, ignore it. This enumerates precisely the aligned suffixes because the recorded positions are individually reachable and the moves use the same admissible gap. Reading only the last pair maps is enough. A common word plus any one starting position fixes every subsequent position, so the length bound is also uniqueness of the entire positional word.

In particular the translation loophole in [Heraclitus's suffix transfer](https://github.com/eliottcassidy2000/math/blob/727a547616711aedb2f643ad9a58be896c4328ff/research/heraclitus-gilbreath-eight-prime-doomed-overlap-81-percent.md) cannot occur: a row-174 input cone has 175 gaps, longer than sixteen. A same-gap suffix in the nine-test wheel would have to use the **same** positions, so no extra doomed vertex is transferred by nonzero translation. This is a uniqueness property of the wheel, not an additional assumption in the online zero-delay certificate.

## Replay

```js
function census() {
function fixture(N){const limit=Math.ceil(2*N*Math.log(2*N)),S=new Uint8Array((limit>>1)+1),lo=new Uint8Array(N),hi=new Uint8Array(N);let prev=0,j=0,lastPrime=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){let x=(p-prev)/2;if(x>255)throw Error('raw overflow');let a=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);lo[j]=a;hi[j]=x<3?a:a+2;if(++j===N){lastPrime=p;break}}prev=p}if(j!==N)throw Error('sieve');return {lo,hi,lastPrime}}

const N=8388608,Q=[3,5,7,11,13,61,809,5897],{lo,hi}=fixture(N);
const period=3*5*7*11*13*61,mask=new Uint8Array(period).fill(1);
for(const q of Q.slice(0,6))for(let j=0;j<period;j+=q)mask[j]=0;
const allowed=p=>p<=5897?Q.every(q=>p===q||p%q):mask[p%period]&&p%809&&p%5897;

const F=[3],X=[],H=[3],A=[];
let vals=new Map, nxt=new Map, best=0,records=[], byShift={};
const key=(p,q)=>p*256+q-p+128;
for(let j=0;j<N;j++){
 X.length=0;A.length=0;
 for(const p of F){let x=p+2*lo[j],y=p+2*hi[j];if(allowed(x)&&!X.includes(x))X.push(x);if(y!==x&&allowed(y)&&!X.includes(y))X.push(y);}
 for(const p of H){let x=p+2*lo[j],y=p+2*hi[j];if(allowed(x)&&!A.includes(x))A.push(x);if(y!==x&&allowed(y)&&!A.includes(y))A.push(y);}
 nxt.clear();
 for(const p of X)for(const q of A)if(p!==q){
   if(Math.abs(q-p)>=128)throw Error("key");
   let d=Math.max(vals.get(key(p-2*lo[j],q-2*lo[j]))??-1,vals.get(key(p-2*hi[j],q-2*hi[j]))??-1)+1;
   nxt.set(key(p,q),d);
   if(d>(byShift[q-p]??-1))byShift[q-p]=d;
   if(d>best){records.push([j+1,p,q,d]);best=d;}
 }
 F.splice(0,F.length,...X);H.splice(0,H.length,...A);[vals,nxt]=[nxt,vals];
}
return {best,byShift,records};
}
const r=census();
if(r.best!==16||r.byShift[12]!==16||r.byShift[-12]!==16)throw Error(JSON.stringify(r));
```

Replaying with the right-hand wheel subject to test 151 as well retains the stated attaining pair. This finite result does not claim a uniform position-lock bound on longer prime tapes.
