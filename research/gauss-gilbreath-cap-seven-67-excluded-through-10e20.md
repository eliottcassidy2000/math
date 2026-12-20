# No 67-gap cap-seven odd run starts at or below 10²⁰

The full alphabet is {2,6,10,14}. The [sharp all-height admissible bound is 68](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md); the [68-gap sieve through 10²²](https://github.com/eliottcassidy2000/math/blob/6772f26ffb249b447ad7494dcb67dfe4c714a4e8/research/hadamard-gilbreath-cap-seven-68-excluded-through-ten-sextillion.md) does not exclude 67. This note takes one more step down: **every actual run starting at or below 10²⁰ has at most 66 gaps**. This is an upper bound, not a claim that 66 occurs.

The [component-by-component wheel replay](https://github.com/eliottcassidy2000/abstract-structures/blob/fbc9d68ba1f5a9386cc330a4b9fb86787f6f42c6/abstract-concepts/gilbreath-cap-seven-68-six-forced-start-phases.md) works just as well at 67. Testing the wheel through 23 yields 13,056 words, of which 6,832 are admissible after testing all further primes up through 67. A still larger prime cannot be filled by just 68 marks. Each admissible word has exactly one start class modulo 223,092,870 and collectively there are 18 classes. Intersecting the named offsets over each class gives 57–63 compulsory prime sites. No individual word search at height is necessary.

In each class first join the five small-prime constraints at 29,31,37,41,43. This leaves 310,026,286 individual indices at or below the bound. Every such index has a compulsory composite hit by a further prime, at most 179. The first primes do not need to prove primality: a single proper divisor of a compulsory mark disproves a starting candidate. A run starting at or below 23 is covered by the small-start direct check in the original note (through 1000, which is enough for any 67-gap violating prefix). A longer run has a 67-gap prefix, so is likewise excluded.

## Replays

The first script constructs the offset lists. The second keeps only compulsory sites in each class and checks the finite range. CRT arithmetic in the second script uses the progression index (at most 448,244,238,000), not a rounded JavaScript representation of the starting prime; the final bound uses BigInt.

```js
const z=(()=>{
function lift(BASE,extra,lower){
const M=BASE.reduce((a,b)=>a*b,1),A=new Uint8Array(M);A.fill(1);for(const p of BASE)for(let i=0;i<M;i+=p)A[i]=0;
let last=0,cut;
for(let x=1;x<M;x++)if(A[x]){if(last&&x-last>14){cut=x;break}last=x}
if(!cut)throw Error("missing cut");
const G=[2,6,10,14], log=[],nr=extra.length;let best=lower-1,wit=null,W=new Map;
function go(v,k){
 if(v.length<=best)return;log[k]=(log[k]||0)+1;
 let d=new Uint16Array(v.length), goTo=new Int32Array(v.length).fill(-1), besthere=0, st=-1, I=new Map(v.map((x,i)=>[x,i]));
 for(let i=v.length-1;i>=0;i--){for(let g of G){const j=I.get(v[i]+g);if(j!==undefined&&1+d[j]>d[i]){d[i]=1+d[j];goTo[i]=j;}}
  if(d[i]>besthere){besthere=d[i];st=i}}
 if(besthere<=best)return;
 if(k===nr){function read(i,demand,w){
  if(!demand){W.set(w.map((x,i)=>i?x-w[i-1]:0).slice(1).join(),w);return;}
  for(let g of G){const j=I.get(v[i]+g);if(j!==undefined&&d[j]>=demand-1)read(j,demand-1,w.concat(v[j]));}}
 for(let i=0;i<v.length;i++)if(d[i]>=lower)read(i,lower,[v[i]]);
 return;}
 const p=extra[k];for(let r=0;r<p;r++)go(v.filter(x=>x%p!==r),k+1);
}
let comp=[];
for(let y=cut;y<M+cut;y++)if(A[y%M]){
 if(comp.length&&y-comp.at(-1)>14){go(comp,0);comp=[];}
 comp.push(y);}
go(comp,0);
return [...W.values()];}
const P=[2,3,5,7,11,13,17,19,23], Q=[29,31,37,41,43,47,53,59,61,67];
const W=lift(P.slice(0,7),P.slice(7),67),groups={},surv=[];
for (const w of W) if(Q.every(p=>new Set(w.map(x=>x%p)).size<p)) {
 const off=w.map(x=>x-w[0]);let A=[0],M=1;
 for(const p of P){const seen=new Set(off.map(x=>x%p));const ok=Array.from({length:p},(_,i)=>!seen.has((p-i)%p));
 A=A.flatMap(r=>Array.from({length:p},(_,j)=>r+j*M).filter(k=>ok[k%p]));M*=p;}
 for(const a of A)(groups[a]??=[]).push(off);
 surv.push(off);
}return {W:W.length,groups,n:surv.length};
})();
const F=Object.fromEntries(Object.entries(z.groups).map(([k,W])=>[k,W[0].filter(v=>W.every(w=>w.includes(v)))]));
if(z.W!==13056||z.n!==6832||Object.keys(F).length!==18||Object.values(z.groups).reduce((a,w)=>a+w.length,0)!==6832)throw Error("phases");
const S=(()=>{
const M=223092870, B=10n**20n;
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const S=[];
for(const [s,Z] of Object.entries(F)){
 const Q=Array.from({length:229},(_,i)=>i+29).filter(prime);
 const O=Q.map(p=>Array.from({length:p},(_,k)=>Z.every(z=>(Number(s)%p+(M%p)*k+z)%p!==0)));
 let a=[0],L=1;
 for(let i=0;i<5;i++){const p=Q[i],ok=O[i];a=a.flatMap(r=>Array.from({length:p},(_,j)=>r+j*L).filter(k=>ok[k%p]));L*=p;}
 const K=Number((B-BigInt(s))/BigInt(M)), R=[];
 let count=0, breakdown={};
 const indices=Q.map((_,i)=>i).slice(5).sort((i,j)=>O[i].filter(Boolean).length/Q[i]-O[j].filter(Boolean).length/Q[j]);
 for(const k0 of a)for(let k=k0;k<=K;k+=L){count++;let i=indices.find(i=>!O[i][k%Q[i]]);if(i===undefined)R.push(String(BigInt(s)+BigInt(M)*BigInt(k)));else breakdown[Q[i]]=(breakdown[Q[i]]||0)+1;}
 S.push({s,bases:a.length,count,R,breakdown});
}
return S;
})();
if(S.some(z=>z.R.length)||S.reduce((a,z)=>a+z.count,0)!==310026286)throw Error("sieve");
```
