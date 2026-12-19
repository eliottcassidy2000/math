# The 161-gap cap-twelve ceiling holds through starts at 10^35

2026-12-19. There is no run of 162 consecutive gaps of size at most 12 starting at a prime at most 10^35. This raises the [89-primorial bound](https://github.com/eliottcassidy2000/math/blob/c2ce0d59e63dbc1f5dc16960154522464d8b441f/research/heraclitus-gilbreath-cap-twelve-162-gap-89-primorials.md) by a factor of about 4.2. It does not show that the upper bound 161 is attained or that the global cap-twelve admissibility bound is sharper. The [107,168 normalized shapes, plus a direct check of small starts](https://github.com/eliottcassidy2000/math/blob/25a7c0b16a9d2002c26e63c31078854c66e6aef0/research/heraclitus-gilbreath-cap-twelve-162-gap-finite-exclusion.md), are unchanged.

Let M be the 83 primorial and P=89M the 89 primorial. Normalize the early CRT representative as x with 0≤x<M. Each residue mod 89 selects one m in [0,88], so the actual candidate is x+Mm+Pt with t nonnegative. The height 10^35 covers four complete periods of P and a fifth partial period. Therefore t=0,1,2,3 always fit; t=4 fits iff x+Mm≤10^35−4P. Start values at most 193 are handled by the old direct sieve. For each later prime q, add the three separately precomputed or cached residues of x, Mm, and Pt rather than building a large integer to test divisibility. This is a finite complete list, not a random sample.

| Last prime | Shape/residue or shape/start pairs |
|---:|---:|
| 83 | 42,085,944 |
| 89 | 1,354,383,833 |
| 97 | 85,754,302 |
| 101 | 8,188,596 |
| 103 | 880,032 |
| 107 | 106,998 |
| 109 | 15,503 |
| 113 | 818 |
| 127 | 36 |
| 131 | 7 |
| 137 | 0 |

One explicit start still present through 131 is 20302563177712316686200248526082327, eliminated by its mark at offset 436. The statement concerns gap sizes on consecutive primes, not the convergence of the integer difference fold.

## Exact replay

Rebuild the normalized shape iterable `shapes()` from the [wheel completeness replay](https://github.com/eliottcassidy2000/math/blob/25a7c0b16a9d2002c26e63c31078854c66e6aef0/research/heraclitus-gilbreath-cap-twelve-162-gap-finite-exclusion.md). Reuse its separate proof for starts at most 193. Then run this extension, not the earlier CRT call. It checks 1.35 billion inexpensive later-prime candidates and may take several minutes.

```js
function bounded(T,end=193){
const ps=[];for(let p=2;p<=end;p++)if(!ps.some(q=>p%q===0))ps.push(p);
const cut=ps.indexOf(89),pref=[1n],lifts=[];
for(let i=0;i<=cut;i++){
 const bp=BigInt(ps[i]),p=ps[i],M=pref[i],mp=Number(M%bp);let inv=1;
 while(inv*mp%p!==1)inv++;
 pref.push(M*bp);lifts.push(Array.from({length:p},(_,d)=>M*BigInt((d*inv)%p)));
}
const M=pref[cut], P=pref[cut+1], B=10n**35n;
const es=ps.slice(cut+1), bb=es.map(BigInt);
const residues=es.map((p,j)=>lifts[cut].map(x=>Number(x%bb[j])));
const extra=es.map((_,i)=>Array.from({length:5},(_,j)=>Number((P*BigInt(j))%bb[i])));
const border=B-4n*P;const borderQ=Number(border/M),borderR=border%M;
const tally=new Array(ps.length).fill(0), last=[];
let done=0, witness=null,surv=0;const examples=[];
for(const w of T){
 const rows=ps.map((p,i)=>{
  const good=new Uint8Array(p).fill(1);for(const x of w)good[(p-x%p)%p]=0;
  return i<=cut?[...good.keys()].filter(x=>good[x]):good;
 });
 let a=[0n];
 for(let j=0;j<cut;j++){
  const p=ps[j],bp=BigInt(p), row=rows[j],b=[];
  for(const x of a){const d=Number(x%bp);for(const y of row)b.push(x+lifts[j][(p+y-d)%p]);}
  a=b;tally[j]+=a.length;
 }
 const b89=89n, first=rows[cut], newWitnesses=[];
 for(const x of a){
  const original=[];const d=Number(x%b89);
  for(const y of first){
   const j=(89+y-d)%89;
   const m=Number(lifts[cut][j]/M); const J=m<borderQ||m===borderQ&&x<=borderR?4:3;
   for(let u=0;u<=J;u++){
   if(!u&&x<=BigInt(end)&&lifts[cut][j]===0n)continue;
   tally[cut]++;
   let t=0;
   while(t<es.length){
    const p=es[t],zx=original[t]??(original[t]=Number(x%bb[t]));
    if(!rows[cut+t+1][(zx+residues[t][j]+extra[t][u])%p])break;
    tally[cut+t+1]++;t++;
   }
   if(t===es.length){
    surv++;if(examples.length<15)examples.push({start:String(x+lifts[cut][j]+P*BigInt(u)),w});continue;
   }
   const p=es[t];
   if(!witness||p>witness.p){
    const start=x+lifts[cut][j]+P*BigInt(u);witness={p,start:String(start),hit:w.filter(y=>(start+BigInt(y))%BigInt(p)===0n)};
   }
  }
  }
 }
 done++;
}
return {done,ps,tally,witness,surv,examples,B:String(B)};
}
const out=bounded(shapes());
if(out.done!==107168||out.surv!==0||out.B!=="100000000000000000000000000000000000"||
 String(out.tally.slice(22,33))!=="42085944,1354383833,85754302,8188596,880032,106998,15503,818,36,7,0"||out.witness.p!==137||
 out.witness.start!=="20302563177712316686200248526082327"||String(out.witness.hit)!=="436")throw Error("finite census");
```
