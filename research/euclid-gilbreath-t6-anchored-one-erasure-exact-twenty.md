# One flagged erasure costs exactly twenty anchored reads on the T6 panel bank

In the [clean ten-read certificate](./euclid-gilbreath-ten-anchors-close-unanchored-wheel.md) a read is one residue at a named index modulo a prime at most 97, with ordinary unanchored admissibility already available. The actual transcript of these 100 panels can be protected against one flagged erased read using **20 fixed reports**, and 19 cannot suffice. No repeat of the same index/modulus is used. This is protection of the actual transcript, not uniform decoding of all compatible tapes.

Eight disjoint single-panel pieces need two reports apiece: with one, its erasure leaves a wrong tape that passed every unanchored veto. Each admits two distinct single-report certificates. The overlapping pair must use at least four. With three, every surviving pair needs to certify, which would make a triangle in the exact clean-pair graph below.

For the 146 wrong-apex tapes in the overlapping pair, form the graph of clean pairs of reads across its 696 allowed index/modulus choices. A read outside a tape's interval has no constraint on that tape. A read inside fixes translation mod p and rejects if it produces a zero. Two reads at different primes cannot additionally conflict (CRT); two at the same prime can also conflict by prescribing different translations. Including this latter possibility, the **only two edges** are the two disjoint clean pairs
```
(435679 mod 19, 435733 mod 31)
(435679 mod 31, 435731 mod 47).
```
There is no triangle. Their four reports suffice, because any single deletion leaves one clean pair untouched. Hence 8*2+4=20. This uses ordinal prime labels, not the prime magnitudes as candidate values.

The exact replay regenerates the complete unanchored wheel's wrong tapes, verifies two individual vetoes for every wrong tape using the displayed bank, and enumerates the 696-vertex graph.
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
const robust=[[185543,3],[185551,3],[360803,3],[360817,3],[407359,3],[407369,3],[790277,3],[790277,5],[1053617,3],[1053617,5],[1240271,3],[1240511,3],[1301957,3],[1301957,5],[1446703,3],[1446713,3],[435679,19],[435733,31],[435679,31],[435731,47]], sharedBad=[], sharedLabels=new Set();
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
    if(robust.filter(veto).length<2)throw Error("erasure bank failed");
    if(p===435817||p===435859){
     shared++;
     sharedBad.push([C,z.slice()]);for(let v of C)sharedLabels.add(v);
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

const ps=[];for(let p=3;p<=97;p+=2){let ok=true;for(let d=2;d*d<=p;d++)if(p%d===0)ok=false;if(ok)ps.push(p);}
const labels=[...sharedLabels].sort((a,b)=>a-b);
const nodes=ps.flatMap(p=>labels.map(q=>[q,p]));
const pre=nodes.map(([q,p])=>sharedBad.map(([C,H])=>{
 const i=C.indexOf(q);if(i===-1)return -1;
 let r=((q-H[i])%p+p)%p;
 return H.some(v=>(v+r)%p===0)?-2:r;
}));
const E=[];
for(let i=0;i<nodes.length;i++)for(let j=i+1;j<nodes.length;j++){
 if(pre[i].every((a,k)=>{let b=pre[j][k];return a===-2||b===-2||(nodes[i][1]===nodes[j][1]&&a>=0&&b>=0&&a!==b);}))
  E.push([nodes[i],nodes[j]]);
}
console.log(nodes.length,E);

```
