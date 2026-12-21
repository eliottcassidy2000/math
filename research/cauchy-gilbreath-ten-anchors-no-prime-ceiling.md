# The ten-anchor bound survives removal of the prime ceiling

[Euclid's ten-anchor theorem](https://github.com/eliottcassidy2000/math/blob/dab61436280407a9136c53fb773e9015c313f9db/research/euclid-gilbreath-ten-anchors-close-unanchored-wheel.md) uses prime moduli at most 97. The same optimum **ten** holds with any odd prime modulus for which the residue test has its original meaning: the actual numbers in the panel must all be nonzero modulo the selected prime. There is still one fixed indexed residue per report, no outside bridge, and the objective is to certify the observed transcript. In particular an actual panel prime is not an allowed modulus for a blanket nondivisibility veto on that panel. A different rule treating equality to a modulus as a supplied exact prime identity is not covered.

The eight disjoint lower-bound witnesses and the ten-read upper bank are unchanged. The only question is whether one larger-prime read can handle the two overlapping panels ending at 435817 and 435859.

## A finite exact bound for all primes

Take the first admissible wrong-apex tape, with doubled-gap offsets z_j. An anchor at the actual ordinal label v_i can veto it only at a prime divisor of one of the explicitly positive integers v_i−z_i+z_j. This converts the entire infinite modulus search into a finite list before considering a second tape. Exact small-integer trial division gives 774 initial anchor/prime pairs. Intersect with the veto sets of all 146 wrong-apex tapes across both panels. The raw intersection has 92 pairs, but **every surviving modulus is itself a prime in the actual union of the two panels**. Thus every raw survivor would veto at least one actual tape as well and is inadmissible for the stated rule. No single valid read works, irrespective of the modulus size.

This extends the finite interior certificate, not the leading Gilbreath wall or a uniform decision guarantee for arbitrary compatible tapes.

## Replay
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
const chosen=[[185543,3],[360803,3],[407359,3],[435679,31],[435731,47],[790277,3],[1053617,3],[1240271,3],[1301957,3],[1446703,3]];
const cut=[5,7,11,13,Infinity],tally=cut.map(()=>[0,0,0]);
let wrong=0,shared=0,covered=true,common=null;
for(const [d,p,C] of out.filter(x=>x[1]===435817||x[1]===435859)){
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
   if(bad===Infinity&&a!==target){
    wrong++;
    const veto=([v,q])=>{let i=C.indexOf(v);return i>=0&&z.some(off=>(v-z[i]+off)%q===0);};
    if(!chosen.some(veto))covered=false;
    if(p===435817||p===435859){
     shared++;
     if(!common){common=[];for(let i=0;i<C.length;i++){let div=new Set();for(let off of z){let v=C[i]-z[i]+off;if(v<=1)throw Error("positive");for(let j=2;j*j<=v;j++)if(v%j===0){div.add(j);do v/=j;while(v%j===0);}if(v>1)div.add(v);}for(let q of div)if(q>2)common.push([C[i],q]);}console.log("first candidate reads",common.length);}
     common=common.filter(veto);
    }
   }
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
const actual=new Set(out.filter(x=>x[1]===435817||x[1]===435859).flatMap(x=>x[2]));
if(shared!==146||!covered||common.length!==92||common.some(([v,q])=>!actual.has(q)))throw Error("bad lower bound");
console.log({shared,rawCommon:common.length,validCommon:0});

```


## One flagged erasure: the twenty-read bound also has no prime ceiling

[Euclid's one-erasure theorem](https://github.com/eliottcassidy2000/math/blob/7aa5f2c8f2eb30a8dbb190d610b4aa23373cc673/research/euclid-gilbreath-t6-anchored-one-erasure-exact-twenty.md) gives the upper bank of twenty reads and a lower bound in the small-prime catalog. The upper bank still works. Eight disjoint panels need at least two reads each in any valid catalog. To need only three reads in the shared neighborhood, its clean two-read graph would have to contain a triangle.

**For all valid prime moduli, the clean two-read graph still has exactly the original two edges** (separated into their site/prime coordinates):
- (435733,31) with (435679,19);
- (435679,31) with (435731,47).

For different-prime reads, rejecting a given rival requires at least one read to veto it individually. A prime that never vetoes individually cannot contribute to such an edge, since no single read suffices. For same-prime reads, also reject a rival when both anchors apply and their forced shifts disagree modulo that prime. An odd prime absent from all single-read factor lists can make those two shifts conflict only if they differ **as integers**. Consequently all such primes are dominated by one generic prime larger than all shifted values and shift differences (the replay uses 1000000007). If it has no clean pair, neither does any of the omitted primes. This removes the prime cutoff without treating same-prime interactions as independent single vetoes.

The two edges have no triangle, so the shared neighborhood needs four reports, and the exact overall budget is twenty. Counting a repeated read as a different physical copy would not produce a three-report bank either: erasing the third report would leave two identical reports, equivalent to one. This is ordinary flagged erasure, not an erroneous residue report.

### Replay for the all-prime two-read graph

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
const chosen=[[185543,3],[360803,3],[407359,3],[435679,31],[435731,47],[790277,3],[1053617,3],[1240271,3],[1301957,3],[1446703,3]];
const cut=[5,7,11,13,Infinity],tally=cut.map(()=>[0,0,0]);
let wrong=0,shared=0,covered=true,common=null;const tapes=[];
for(const [d,p,C] of out.filter(x=>x[1]===435817||x[1]===435859)){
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
   if(bad===Infinity&&a!==target){
    wrong++;
    const veto=([v,q])=>{let i=C.indexOf(v);return i>=0&&z.some(off=>(v-z[i]+off)%q===0);};
    if(!chosen.some(veto))covered=false;
    if(p===435817||p===435859){
     shared++;tapes.push({p,C,z:[...z]});
     if(!common){common=[];for(let i=0;i<C.length;i++){let div=new Set();for(let off of z){let v=C[i]-z[i]+off;if(v<=1)throw Error("positive");for(let j=2;j*j<=v;j++)if(v%j===0){div.add(j);do v/=j;while(v%j===0);}if(v>1)div.add(v);}for(let q of div)if(q>2)common.push([C[i],q]);}}
     common=common.filter(veto);
    }
   }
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

{
const T=tapes, sites=[...new Set(T.flatMap(t=>t.C))].sort((a,b)=>a-b), panel=T.map(t=>new Map(t.C.map((x,i)=>[x,i]))), bits=T.map((_,i)=>1n<<BigInt(i)), ALL=(1n<<BigInt(T.length))-1n;
const bank=new Map(), M=440000, sp=new Int32Array(M+1);
for(let x=2;x<=M;x++)if(!sp[x])for(let j=x;j<=M;j+=x)if(!sp[j])sp[j]=x;
for(let i=0;i<T.length;i++){const {C,z}=T[i];for(let k=0;k<C.length;k++){const p=C[k];for(const x of z){let w=p-z[k]+x;if(w>M||w<2)throw Error(w);while(w>1){const q=sp[w];if(q>2){if(!bank.has(q))bank.set(q,new Map());const O=bank.get(q);O.set(p,(O.get(p)??0n)|bits[i]);}do w/=q;while(w%q===0);}}}}
const pc=x=>{let k=0;while(x){x&=x-1n;k++;}return k;};
const valid=(p,q)=>!T.some(t=>t.C.includes(p)&&t.C.includes(q));
const groups=new Map();const V=[];
for(const [q,O] of [...bank,[1000000007,new Map()]]){
 const G=sites.filter(p=>valid(p,q)).map(p=>{const h=O.get(p)??0n;return {p,q,h,id:V.length,n:pc(h),a:panel.map((m,i)=>m.has(p)?(p-T[i].z[m.get(p)])%q:-1)};});
 for(let j=0;j<G.length;j++)G[j].id=V.length+j;
 V.push(...G);groups.set(q,G);
}
const edges=[], adj=new Map();
function add(u,v){edges.push([u,v]);if(!adj.has(u.id))adj.set(u.id,[]);if(!adj.has(v.id))adj.set(v.id,[]);adj.get(u.id).push(v.id);adj.get(v.id).push(u.id);}
const nz=V.filter(x=>x.n).sort((a,b)=>b.n-a.n);
for(let i=0;i<nz.length;i++)for(let j=i+1;j<nz.length&&nz[i].n+nz[j].n>=T.length;j++){const u=nz[i],v=nz[j];if(u.q!==v.q&&(u.h|v.h)===ALL)add(u,v);}
for(const W of groups.values())for(let i=0;i<W.length;i++)for(let j=i+1;j<W.length;j++){let u=W[i],v=W[j],H=ALL^(u.h|v.h),b=true;while(H){let bit=H&-H,k=bit.toString(2).length-1;H^=bit;if(u.a[k]<0||v.a[k]<0||u.a[k]===v.a[k]){b=false;break;}}if(b)add(u,v);}
const triangles=[];for(const [u,v] of edges)for(const w of adj.get(u.id))if(w>u.id&&w>v.id&&adj.get(v.id).includes(w))triangles.push([u,v,V[w]].map(z=>[z.p,z.q]));

if(edges.length!==2 || triangles.length)throw Error("unexpected bank graph");
console.log(edges.map(e=>e.map(v=>[v.p,v.q])));
}
```
