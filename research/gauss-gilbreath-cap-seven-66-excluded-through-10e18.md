# No 66-gap run in the full odd cap-seven alphabet through 10¹⁸

A consecutive-prime run starting at or below 10¹⁸ and using only gaps {2,6,10,14} has **at most 65 gaps**. This improves the known finite ceiling of 66 on this height range; it does not claim a run of 65 exists. The all-height admissible ceiling stays [68](https://github.com/eliottcassidy2000/math/blob/35414d9291b568f4ca8dde12603a9a72eb558a69/research/gauss-gilbreath-full-cap-seven-odd-alphabet-ceiling-68.md).

Use the [near-extremal CRT sieve](https://github.com/eliottcassidy2000/math/blob/37bfb588a5d8ccd501915f1bab5eeceb24370cd1/research/hadamard-gilbreath-cap-seven-67-excluded-through-10e21.md) at length 66, without assuming that words extend to length 67. There are 32,064 candidate words through the wheel at 23 and 23,272 admissible ones after checking the remaining primes through 67. No larger prime can be covered by 67 marks. The missing classes through 23 yield exactly 34 possible start residues modulo 223,092,870. There are 23,592 word-to-residue assignments: some words allow more than one residue, so replacing each missing-class list with a singleton would drop possibilities.

Intersect the named offsets within each of the 34 classes. There are between 53 and 62 compulsory marks, depending on class. Sieve those marks for divisibility by 29,31,37,41,43, keeping all admissible phases of the progression index. Up to the height bound this leaves 10,536,121 candidates. Every candidate has a compulsory mark divisible by a further prime at most 127. All candidate starts are greater than the sieving primes, so those divisors are proper. Starts at or below 23 are covered separately by the small-start check of the original note: a 66-gap violation would fit up to 947. A longer run also has a 66-gap prefix, so it cannot occur either.

## Exact replay
```js
const A=(()=>{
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
const W=lift(P.slice(0,7),P.slice(7),66),groups={},surv=[];
for (const w of W) if(Q.every(p=>new Set(w.map(x=>x%p)).size<p)) {
 const off=w.map(x=>x-w[0]);let A=[0],M=1;
 for(const p of P){const seen=new Set(off.map(x=>x%p));const ok=Array.from({length:p},(_,i)=>!seen.has((p-i)%p));
 A=A.flatMap(r=>Array.from({length:p},(_,j)=>r+j*M).filter(k=>ok[k%p]));M*=p;}
 for(const a of A)(groups[a]??=[]).push(off);
 surv.push(off);
}return {W:W.length,groups,n:surv.length};
})();
const F=Object.fromEntries(Object.entries(A.groups).map(([k,W])=>[k,W[0].filter(v=>W.every(w=>w.includes(v)))]));
if(A.W!==32064||A.n!==23272||Object.keys(F).length!==34||Object.values(A.groups).reduce((a,b)=>a+b.length,0)!==23592)throw Error("catalog");
const S=(()=>{
const M=223092870, B=10n**18n;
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
if(S.some(z=>z.R.length)||S.reduce((a,z)=>a+z.count,0)!==10536121||Math.max(...S.flatMap(z=>Object.keys(z.breakdown).map(Number)))!==127)throw Error("sieve");
```
