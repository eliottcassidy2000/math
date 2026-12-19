# The one-deletion quintuple replay has sharp prime cutoff 131

The [38 relative-start vectors and common mark arrays](https://github.com/eliottcassidy2000/math/blob/f5cb8b804866ea169b77aa5477b59af6a1666374/research/weil-gilbreath-all-82-quintuples-mark-only-10e36.md) encode the 82 marked-admissible mixed quintuple placements with start spread at most 8·10¹². Through first start **10³⁶**, every vector/start pair has **at least two distinct composite common marks**, using proper prime divisors at most **131**. The bound is sharp for an increasing prime prefix. This independently confirms and sharpens [Newton's one-deletion test](https://github.com/eliottcassidy2000/abstract-structures/blob/be97c3b22b934517aa80f395e5af0f68bcfb9212/abstract-concepts/gilbreath-five-block-common-marks-one-deletion.md).

The unique vector/start pair still indistinguishable from at most one failure after screening through 127 is:
```
relative starts = 0,1483135966944,3703520295232,6768875335854,7005280204050
start = 517877975869900131179018671778674717
offset 210 has divisor 71
offset 6768875335896 has divisor 131
```
Both are common marks. The second is local offset 42 in block four. Different divisors hitting a *single* offset still count as only one failure. No assumption on unmarked composites is used. This does not say either sole candidate after 127 has only one composite mark before testing larger primes.

## Replay

Use the variable `common` computed by the linked preceding replay. Each entry is [one representative type word, the relative starts, the ordered list of common marks]. At a prime store the new failure as a tag: zero, one named mark, or an immediate rejection for at least two marks. Partial CRT tags combine by idempotent union: two copies of the same mark survive, two different marks die. Choose the early CRT primes by their fraction of residues with at most one failure. Each subsequent periodic sieve updates exactly the same tag on array indices. All small starts are tested by literal primality on the first common block. There are 63,550 partial classes and 285,147,250 vector/start candidates after the CRT split in this replay. The early primes are at most 103, so the other 37 vectors are automatically excluded through 127 when their last recorded elimination needs at most 127. A separate run at 127 verifies the sole exception on the remaining vector.

```js

function robust(rows,B,cap){
 const primes=Array.from({length:cap-1},(_,i)=>i+2).filter(p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true;});
 const out=[];
 for(const [w,h,A] of rows){
  const elig=A.filter(z=>z<=294 && z<=h[1]);
  const isPrime=x=>x>=2&&Array.from({length:Math.floor(Math.sqrt(x))-1},(_,i)=>i+2).every(p=>x%p);
  if(elig.length<46)throw Error("first board");
  for(let s=1;s<=2000;s++)if(elig.filter(z=>!isPrime(s+z)).length<=1)throw Error("small");
  const Q=primes.map(p=>{
   const seen=Array(p).fill(0);
   A.forEach((z,i)=>{const r=(p-z%p)%p;seen[r]=seen[r]===0?i+1:255;});
   return {p,P:BigInt(p),seen,total:seen.filter(i=>i!==255).length,clean:seen.filter(i=>!i).length};
  });
  const sorted=Q.slice().sort((a,b)=>a.total*b.p-b.total*a.p||a.clean*b.p-b.clean*a.p||a.p-b.p);
  const basis=[];let step=1n;
  for(let i=0;B/step>100000n;i++){const x=sorted[i];if(!x)throw Error("too many");basis.push(x);step*=x.P;}
  const selected=new Set(basis.map(x=>x.p)),rest=Q.filter(x=>!selected.has(x.p));
  let phases=0,total=0n,last=0,lasts=[],surv=[];
  function walk(s,m,k,tag){
   if(s>B)return;
   if(k<basis.length){
    const {P,p,seen}=basis[k],a=Number(s%P),b=Number(m%P);let inv=1;while((inv*b)%p!==1)inv++;
    for(let r=0;r<p;r++){const x=seen[r];if(x!==255&&(!tag||!x||tag===x))
     walk(s+m*BigInt((r+p-a)*inv%p),m*P,k+1,tag||x);}
    return;
   }
   if(s<=2000n)throw Error("small representative");
   const N=1+Number((B-s)/step),S=new Uint8Array(N);if(tag)S.fill(tag);let alive=N;
   phases++;total+=BigInt(N);
   for(const {p,P,seen} of rest){
    const a=Number(s%P),b=Number(step%P);let inv=1;while(inv*b%p!==1)inv++;
    for(let r=0;r<p;r++){const t=seen[r];if(!t)continue;
     for(let j=(r+p-a)*inv%p;j<N;j+=p)if(S[j]!==255){
      if(t===255||(S[j]&&S[j]!==t)){
       S[j]=255;if(!--alive){
        if(p>=last){if(p>last){last=p;lasts=[];}const start=s+BigInt(j)*step;
         lasts.push(start.toString());}
        return;
       }
      }else S[j]=t;
     }
    }
   }
   for(let j=0;j<N;j++)if(S[j]!==255)surv.push([(s+BigInt(j)*step).toString(),S[j]?A[S[j]-1]:null]);
  }
  walk(0n,1n,0,0);
  out.push({w,h,phases,total:total.toString(),basis:basis.map(x=>x.p),last,lasts,surv});
 }
 return out;
}

const data=robust(common,10n**36n,163);
const hard=data.filter(x=>x.last>127);
if(data.length!==38||data.some(x=>x.surv.length)||hard.length!==1||hard[0].last!==131||
   data.reduce((m,x)=>m+x.phases,0)!==63550||
   data.reduce((m,x)=>m+BigInt(x.total),0n)!==285147250n||
   Math.max(...data.flatMap(x=>x.basis))!==103) throw Error("full screen");
const h=[0,1483135966944,3703520295232,6768875335854,7005280204050],n="517877975869900131179018671778674717";
if(String(hard[0].h)!==String(h))throw Error("wrong vector");
const row=common.find(x=>String(x[1])===String(h));
const at127=robust([row],10n**36n,127)[0].surv;
if(JSON.stringify(at127)!==JSON.stringify([[n,210]])||
  !row[2].includes(210)||!row[2].includes(6768875335896)||
  (BigInt(n)+210n)%71n||(BigInt(n)+6768875335896n)%131n)throw Error("witness");
```
