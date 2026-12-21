# Ten marked prime-residue reads close the complete unanchored-wheel remainder

The [unanchored admissibility test](./euclid-gilbreath-hundred-panels-unanchored-wheel-admissibility.md) left 176 opposite-apex tapes in ten of the 100 panels. The other 90 need no reads. A read here supplies one actual residue at a named ordinal location, modulo a selected prime at most 97. The candidate's shift is then fixed for that modulus: if its doubled-gap offsets from the beginning are H and its offset at the mark is h, its hypothetical residues are v−h+H, where v is the observed residue. Reject when that vector hits zero. This applies to the planted transcript, not uniform diagnosis for an arbitrary tape.

**Exactly ten such reads suffice and are necessary in this catalog.** A certificate, with actual prime labels only naming the locations, is
```
185543 mod 3     360803 mod 3      407359 mod 3
435679 mod 31    435731 mod 47     790277 mod 3
1053617 mod 3    1240271 mod 3     1301957 mod 3
1446703 mod 3
```
Eight of the ten unresolved panels have disjoint ordinal intervals from one another and from the remaining two. Each such interval must receive at least one report: zero leaves an already admissible opposite-apex tape. The shared pair ending 435817 and 435859 has 146 opposite-apex tapes; no single indexed read with prime at most 97 rejects them all. Therefore it needs at least two. The replay tests that last condition by intersecting all single-read veto sets for the 146 tapes. This lower bound holds even if several reads may be interpreted jointly, since nine total would leave only one in that shared interval. A bigger modulus, pooled queries, or a reading outside the containing panel with an independently supplied cross-panel bridge is not covered by this lower bound.

No exact gaps or boundary spans are imposed. The two rare moduli anchor the phase; they do not act like extra unanchored veto primes. Result remains finite and interior, not a proof of Gilbreath's first-column conjecture.
 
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
   if(bad===Infinity&&a!==target){
    wrong++;
    const veto=([v,q])=>{let i=C.indexOf(v);return i>=0&&z.some(off=>(v-z[i]+off)%q===0);};
    if(!chosen.some(veto))covered=false;
    if(p===435817||p===435859){
     shared++;
     if(!common){common=[];for(let q=3;q<=97;q+=2){let prime=true;for(let d=2;d*d<=q;d++)if(q%d===0)prime=false;if(prime)for(let v of C)common.push([v,q]);}}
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
console.log(tally,wrong,shared,covered,common.length);
```
