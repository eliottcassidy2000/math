# Actual cap-seven odd runs have at most 63 gaps through 10^18

No 64-gap stretch of consecutive primes with every gap in {2,6,10,14} starts at or below 10^18. This lowers the finite ceiling by one relative to the [65-gap exclusion](https://github.com/eliottcassidy2000/math/blob/c816d3b8851de02c49981e61d3c602486d6939c7/research/gilbreath-cap7-no-66-run-through-223e18.md), at a smaller height cap. It does not give a 63-gap witness or an all-height bound.

The nested wheel census gives 104,240 words before applying primes 29 through 67 and **71,554** after. Of those, 70,514 force a unique starting phase mod 223092870, 752 have two missing residues mod 19, and 288 have two missing residues mod 23. No word has both ambiguities. The **80** resulting start phases each have between 45 and 60 compulsory marks, obtained by intersecting the offset sets of all its words. The bounded CRT audit leaves 4,071,882 individual candidates after the progression stage, all killed by a divisor at most 199 of a known compulsory mark. No probabilistic primality test is involved.

The argument is the same as the [multi-phase 66-gap audit](https://github.com/eliottcassidy2000/math/blob/166e81797a53698203327e0b85a5ca968fc72dd9/research/hadamard-gilbreath-cap-seven-66-excluded-through-10e20.md), with both possible ambiguous primes carried explicitly. The earlier small-start check rules out starts at or below 23. Every longer run has a 64-gap prefix, proving the stated actual bound.

## Complete replay

```js
const census=(N)=>{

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

const W=lift(P.slice(0,7),P.slice(7),N), B={},hist={};let admiss=0;
for(let w of W)if(Q.every(p=>new Set(w.map(x=>x%p)).size<p)){
 admiss++;w=w.map((x,i)=>x-w[0]);let R=[0],M=1,counts=[];
 for(let p of P){let S=new Set(w.map(x=>x%p));let good=Array.from({length:p},(_,i)=>i).filter(x=>!S.has((p-x)%p));counts.push(good.length);R=R.flatMap(a=>good.map(g=>{let y=a;while(y%p!==g)y+=M;return y;}));M*=p;}
 hist[counts.join()]=(hist[counts.join()]||0)+1;
 for(let a of R)(B[a]??=[]).push(w);
}
return {B,raw:W.length,admiss,hist};

};


function audit(B,N){
 const M0=223092870n, primes=[];for(let p=29;p<=503;p++)if(!Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(i=>p%i===0))primes.push(p);
 let out={};
 for(let [a,W] of Object.entries(B)){
  let req=W[0].filter(x=>W.every(w=>w.includes(x)));
  let Q=primes.map(p=>{let seen=new Set(req.map(x=>(p-x%p)%p)),good=Array.from({length:p},(_,i)=>i).filter(i=>!seen.has(i));return {p,q:BigInt(p),seen,good};});
  Q.sort((a,b)=>(Math.log(a.good.length)/Math.log(a.p))-(Math.log(b.good.length)/Math.log(b.p)));
  let steps=[],staticFails=0,surv=[],firstFail={},touched=0;
  let M=[M0];for(let {q} of Q)M.push(M.at(-1)*q);
  let inverse=Q.map(({p,q},i)=>{let m=Number(M[i]%q),z=1;while((z*m)%p!==1)z++;return z;});
  function go(r,i){steps[i]=(steps[i]||0)+1;if(M[i]>N){
    touched++;
    for(let j=i;j<Q.length;j++){let {p,q,seen}=Q[j];if(seen.has(Number(r%q))){firstFail[p]=(firstFail[p]||0)+1;return;}}
    surv.push(String(r));return;
   }
   let {p,q,good}=Q[i],s=Number(r%q);for(let g of good){let u=(g-s+p)*inverse[i]%p,rr=r+BigInt(u)*M[i];if(rr<=N)go(rr,i+1);}
  }
  go(BigInt(a),0);out[a]={req:req.length,steps,touched,surv,largestReject:Math.max(...Object.keys(firstFail).map(Number)),crt:Q.slice(0,steps.length-1).map(x=>[x.p,x.good.length])};
 }
 return out;
}


const c=census(64), result=Object.values(audit(c.B,10n**18n));
if(c.raw!==104240||c.admiss!==71554||result.length!==80||result.some(x=>x.surv.length)||
 result.reduce((s,x)=>s+x.touched,0)!==4071882||Math.max(...result.map(x=>x.largestReject))!==199)throw Error("exclusion");
```
