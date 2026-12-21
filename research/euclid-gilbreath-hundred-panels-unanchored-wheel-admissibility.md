# Ninety of 100 depth-six residual panels need no residue reports

[Hardy's seven-panel mod-15 test](./hardy-gilbreath-seven-panels-zero-residue-reads-mod15-wheel.md) suggests dropping the actual starting residues. On the [100 selected T6 panels](./euclid-gilbreath-depth-six-hundred-panels-direct-raw-certificates.md), the following are counts of **distinct raw tapes per panel**, deduplicating different possible starting residues. The exact raw data are only used to prepare bands and parity and recall the correct answers.

| All prime vetoes through | Panels certified with no residue input | Among those, apex 2 | Total compatible tapes over all 100 |
|---:|---:|---:|---:|
| 5 | 74 | 0 | 42868 |
| 7 | 84 | 3 | 7033 |
| 11 | 88 | 3 | 3224 |
| 13 | 90 | 3 | 2214 |
| Every prime | 90 | 3 | 2107 |

No endpoint span, actual start phase, folded cap, or binary-lane assumption is used to verify these apices. The original filters select the panel labels only. The other ten panels each have an opposite-apex tape that survives **every unanchored finite prime wheel**. These are residue-admissible tapes, not necessarily prime tuples and certainly not asserted to be consecutive primes.

Proof of the exact wheel shortcut: for a fixed raw tape, put 0 and all twice-half-gap prefix sums in a set H of offsets. For each prime p a phase avoiding zero exists exactly when H mod p omits a residue. Existence for each p separately is sufficient for every finite joint wheel by CRT. For p>|H| this is automatic, so no growing product modulus is needed. p=2 also imposes nothing after parity of the start is chosen because all offsets are even. The useful distinction is between enumerating phases to generate a tape and the independence of phase *existence* after the tape is named.

The panel ending 1,446,761 is a small witness: with the full unanchored wheel exactly two tapes survive, giving apices 0 and 2. The latter tape is
```
3,8,9,18,1,9,2,3,15,3,3,6,3,12,10,5,6,15,3,12,7,6,9,5,6,4,6,20,21,4,14,12,3,1,5,4,11,7,8,6,3,7,3,23
```
Thus choosing yet more unanchored sieve primes cannot make this verifier complete. A next test must anchor some phases, or exploit constraints stronger than ordinary tuple admissibility.

## Replay
The first block selects the same 100 panels by the prior filtering method. The verification code deduplicates mod-15 paths by their word of binary choices; all later wheel tests are made directly on the prefix residues.
```js
const N=2000000,ds=[10,30,60,100,122,150],T=6,B=2*T+2;
const comp=new Uint8Array(N+1);for(let i=2;i*i<=N;i++)if(!comp[i])for(let j=i*i;j<=N;j+=i)comp[j]=1;
const primes=[];for(let p=3;p<=N;p+=2)if(!comp[p])primes.push(p);
const D=new Uint16Array(151),ring=ds.map(()=>new Uint8Array(B)),out=[];
for(let t=1;t<primes.length;t++){
 let x=(primes[t]-primes[t-1])/2;
 for(let j=0;j<=Math.min(t-1,150);j++){let q=D[j];D[j]=x;x=Math.abs(x-q);}
 for(let j=0;j<ds.length;j++){
  let d=ds[j],b=ring[j];b[t%B]=D[d];if(t-B<d)continue;
  let y=Array.from({length:B},(_,i)=>b[(t-B+1+i)%B]), M=Math.max(...y);
  if(M<2||M>3||y.some((x,i)=>!(i%2)&&x>1))continue;
  let z=y.filter((x,i)=>!(i%2)),a=y.filter((x,i)=>i%2).map(x=>(1<<(x%2))|(x%2+2<=M?1<<(x%2+2):0)), cost=a.map(()=>0),ladder=false;
  while(a.length>1){
   let g=z.slice(1);if(g.length>=3&&(g.length%2)&&g.every((x,i)=>x===(1^(i%2))))ladder=true;
   const c=[];for(let i=0;i<g.length;i++){let v=0;for(let x=0;x<=M;x++)for(let y=0;y<=M;y++)if((a[i]>>x&1)&&(a[i+1]>>y&1))v|=1<<Math.abs(Math.abs(x-g[i])-Math.abs(y-g[i]));c.push(v);}
   cost=g.map((x,i)=>Math.min(cost[i],cost[i+1])+x);a=c;z=g.map((x,i)=>x^z[i]);
  }
  if(cost[0]>M-2||ladder||!(a[0]>>(2+z[0])))continue;
  const C=primes.slice(t-B-d,t+1);
  out.push([d,primes[t],C]);
 }
}

function fold(a){
  for(let n=a.length-1;n>0;n--)for(let j=0;j<n;j++)a[j]=Math.abs(a[j]-a[j+1]);
  return a[0];
}
const cut=[5,7,11,13,Infinity],tally=cut.map(()=>[0,0,0]);
for(const [d,p,C] of out){
 const raw=C.slice(1).map((v,j)=>(v-C[j])/2),target=fold(raw.slice());
 const b=raw.map(x=>{let l=1+4*Math.floor((x-1)/4);return l+ +(l%2!==x%2)});
 const n=b.length,ps=[],seen=new Set(),stats=cut.map(()=>[0,0]),path=[],z=[0];
 for(let p=7;p<=n+1;p++){
   let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0)ok=false;
   if(ok)ps.push(p);
 }
 function go(i,r,key){
  if(i===n){
   if(seen.has(key))return;seen.add(key);
   const bad=ps.find(p=>new Set(z.map(x=>x%p)).size===p)??Infinity;
   const a=fold(path.slice());
   for(let j=0;j<cut.length;j++)if(bad===Infinity||bad>cut[j]){stats[j][0]++;stats[j][1]+=+(a!==target);}
   return;
  }
  for(let w=b[i];w<=b[i]+2;w+=2){
   let q=(r+2*w)%15;if(q%3&&q%5){path[i]=w;z[i+1]=z[i]+2*w;go(i+1,q,key*2n+BigInt(w!==b[i]));}
  }
 }
 for(const r of [1,2,4,7,8,11,13,14])go(0,r,0n);
 for(let j=0;j<cut.length;j++){
  const [n,bad]=stats[j];if(!n)throw Error("empty panel");
  tally[j][0]+=+!bad;tally[j][1]+=+(!bad&&target>1);tally[j][2]+=n;
 }
}
console.log(tally);
```
