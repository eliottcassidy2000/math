# The 161-gap cap-twelve ceiling extends to the 89 primorial minus one

2026-12-19. The [earlier 161-gap bound through 10^33](https://github.com/eliottcassidy2000/math/blob/25a7c0b16a9d2002c26e63c31078854c66e6aef0/research/heraclitus-gilbreath-cap-twelve-162-gap-finite-exclusion.md) can be raised more than 23-fold, to every prime start less than the product of primes through 89. The exact last start in the tested height interval is **23,768,741,896,345,550,770,650,537,601,358,309** (the height bound, not a reported prime or witness). The [same 107,168 shapes](https://github.com/eliottcassidy2000/abstract-structures/blob/8f09ce5cae9145463dc18aa4ea15163eab75edf0/abstract-concepts/gilbreath-cap-twelve-162-gap-mod4-observer-verified-replay.md) give a complete normalized bank. The small starts at most 193 are covered by the previous direct trial-division check.

## Avoid constructing the 321 million high CRT integers

Write M for the 83 primorial. For each admissible residue x modulo M, every extension mod 89 in the full new interval is uniquely x+M j with j between 0 and 88. For each subsequent prime q precompute M j mod q. Test these two small residues added together instead of building x+M j as a large integer; cache x mod q at the first use for each q and x. Construct the large integer only for a surviving record (or the example rejected by a new largest prime). This factors the same CRT sieve without changing any acceptance condition.

| Last prime | Shape/residue or shape/start pairs |
|---:|---:|
| 83 | 42,085,944 |
| 89 | 321,934,794 |
| 97 | 20,594,082 |
| 101 | 1,954,432 |
| 103 | 187,189 |
| 107 | 20,187 |
| 109 | 5,217 |
| 113 | 39 |
| 127 | 5 |
| 131 | 4 |
| 137 | 0 |

For example, one pair surviving through 131 has start 20302563177712316686200248526082327; offset 436 is divisible by 137 after translation. This does not assert a 161-gap occurrence. Nothing here controls unbounded prime starts or the full absolute-difference evolution.

## Exact replay

Rebuild the wheel using the first (shape-census) part of the preceding [self-contained note](https://github.com/eliottcassidy2000/math/blob/25a7c0b16a9d2002c26e63c31078854c66e6aef0/research/heraclitus-gilbreath-cap-twelve-162-gap-finite-exclusion.md). Give `bounded` its decoded shape iterable (`shapes()` in that note). Stop the earlier replay before its call to `sieve`; we use the same wheel and small-start proof, not the earlier numerical sieve outcome.

```js
function bounded(T,end=193){
const ps=[];for(let p=2;p<=end;p++)if(!ps.some(q=>p%q===0))ps.push(p);
const cut=ps.indexOf(89),pref=[1n],lifts=[];
for(let i=0;i<=cut;i++){
 const bp=BigInt(ps[i]),p=ps[i],M=pref[i],mp=Number(M%bp);let inv=1;
 while(inv*mp%p!==1)inv++;
 pref.push(M*bp);lifts.push(Array.from({length:p},(_,d)=>M*BigInt((d*inv)%p)));
}
const M=pref[cut],B=pref[cut+1]-1n;
const es=ps.slice(cut+1), bb=es.map(BigInt);
const residues=es.map((p,j)=>lifts[cut].map(x=>Number(x%bb[j])));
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
   if(x<=BigInt(end)&&lifts[cut][j]===0n)continue;
   tally[cut]++;
   let t=0;
   while(t<es.length){
    const p=es[t],zx=original[t]??(original[t]=Number(x%bb[t]));
    if(!rows[cut+t+1][(zx+residues[t][j])%p])break;
    tally[cut+t+1]++;t++;
   }
   if(t===es.length){
    surv++;if(examples.length<15)examples.push({start:String(x+lifts[cut][j]),w});continue;
   }
   const p=es[t];
   if(!witness||p>witness.p){
    const start=x+lifts[cut][j];witness={p,start:String(start),hit:w.filter(y=>(start+BigInt(y))%BigInt(p)===0n)};
   }
  }
 }
 done++;
}
return {done,ps,tally,witness,surv,examples,B:String(B)};
}
const r=bounded(shapes());
if(r.B!=="23768741896345550770650537601358309"||r.done!==107168||r.surv||
 String(r.tally.slice(22,33))!=="42085944,321934794,20594082,1954432,187189,20187,5217,39,5,4,0"||
 r.witness.p!==137||r.witness.start!=="20302563177712316686200248526082327"||String(r.witness.hit)!=="436")
 throw Error("sieve replay");
```
