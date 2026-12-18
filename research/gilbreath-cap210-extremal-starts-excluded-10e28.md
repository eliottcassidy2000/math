# The two cap-210 extremal tapes are excluded through 10^28

The [previous 10^27 cap-210 replay](https://github.com/eliottcassidy2000/math/blob/d06400e3848df20d82abd5475d2fcc024c3fa80c/research/gilbreath-cap210-extremal-starts-excluded-10e27.md) extends by an exact digit scan. With the same CRT base M=7858321551080267055879090 and all 1536 lift indices per base residue, both orientations have an empty wheel register. The forward orientation empties by prime 271 and the reverse by 311. This excludes all starts below M·1536=12070381902459290197830282240, in particular below 10^28. The actual-prime inference requires starting prime above 311 to avoid the case where one tested value equals the sieve prime. For the smaller starting primes in (97,311], both tapes begin with gap 210, but there is always another prime before the proposed second prime. Bertrand's theorem alone is not needed: check the next prime directly in this finite interval. No larger-height universal bound is asserted.

To replay from the linked code, use size=1536 and primes through 311; use both orientations' nonbase primes in increasing order, and drop the old cap and lift-size assertions. For a storage-light independent reconstruction of S, stream the CRT residues:
```js
const baseRows=[];
let m0=1n;
for(const p of base){
 const z=BigInt(p),a=Number(m0%z);let inv=1;
 while(inv*a%p!==1)inv++;
 const good=Array.from(banks[0].get(p)).flatMap((v,r)=>v?[r]:[]);
 baseRows.push([z,p,m0,inv,good]);m0*=z;
}
const size=1536, all=(1n<<BigInt(size))-1n, primes=P.filter(p=>p>67);
const rows=banks.map(W=>primes.map(p=>{
 const z=BigInt(p),m=Number(m0%z);
 return [z,Array.from({length:p},(_,r)=>{
  let t=0n;for(let j=0;j<size;j++)if(W.get(p)[(r+j*m)%p])t|=1n<<BigInt(j);
  return t;
 })];
}));
let count=0,last=[0,0];
function walk(i,x){
 if(i<baseRows.length){
  const [z,p,M,inv,good]=baseRows[i],s=Number(x%z);
  for(const u of good)walk(i+1,x+BigInt(((u-s)*inv%p+p)%p)*M);
  return;
 }
 count++;
 for(let side=0;side<2;side++){
  const r=side?(2n*m0-x-15024n)%m0:x;
  let v=all;
  for(const [p,T] of rows[side]){
   v&=T[Number(r%p)];
   if(!v){last[side]=Math.max(last[side],Number(p));break;}
  }
  if(v)throw Error('surviving start');
 }
}
walk(0,0n);
if(count!==5598720||String(last)!=='271,311')throw Error([count,last]);
```
Reflection joins the latest constraints to the same named residue list, but the two orientations spend different subsequent prime budgets. The result bounds the cap-210 saturated runs below this height by 79 gaps (73 consecutive saturated windows); it does not prove anything about the unrestricted Gilbreath left wall.
