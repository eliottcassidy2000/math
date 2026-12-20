# No cyclic five-erasure bank shrinks to 26 by deleting two lanes and adding one, even after rebasing

The unrestricted minimum is [26 or 27](https://github.com/eliottcassidy2000/abstract-structures/blob/2a7d5071b062648b57957badcf37360c40e7ecde/abstract-concepts/elliptic-five-erasure-25-parity-gram-obstruction.md). This excludes two neighborhoods of all [twelve optimal cyclic 27-lane banks](https://github.com/eliottcassidy2000/math/blob/857b1ab72aa145ddc8904932042fdaf51f3dbecb/research/hardy-elliptic-four-five-erasure-transitive-twenty-seven.md), allowing **any** new assignment of the nine named CM rows. The [fixed-basis deletion/addition test](https://github.com/eliottcassidy2000/math/blob/5adb26a4fe83693e22c07ca4a6201dbd5d7ead/research/heraclitus-elliptic-five-erasure-no-25-lane-gram-rank.md) is therefore not the limitation of this obstruction.

* **One deletion:** all 36 deletion orbits have ambient distance seven and exactly three eligible independent rows.
* **Two deletions and one addition:** 468 deletion-pair orbits give 152,256 additions passing the necessary ambient distance-seven test. The eligible rows span rank 0,1,2,3,4 in respectively 48,630; 80,994; 20,334; 2,292; 6 cases. Rank nine is required. The rank-four maximum includes the parent cyclic seeds (3,11,41), deleting (11,41) and adding 153.

A row is eligible exactly when every other nonzero coefficient choice projects to at least six coordinates outside its support. Check the full set of 511 coefficient vectors, not just the original named rows. Reassigning the CM basis is possible iff the good rows span rank nine. In a 26-lane solution no named row weighs six, and hence no ambient word weighs six: it would need to be disjoint from every named row and therefore would be supported on zero columns. Thus ambient distance seven is a necessary filter. Named rows have weights 7–9, since their outside codes need at least 17 sites.

For the delete-two replace-one neighborhood, on the length-25 core a projected weight below five cannot be repaired by one new bit. Every weight-five projection gives two exact requirements: the new column pairs to zero with the prospective named row and to one with the competing coefficient vector. Intersect these linear tests with the ambient repair requirements. This is why a basis can be changed *after* each added column without restarting a rank search. Re-adding either deleted column is allowed and includes the simple puncture case. Cyclic rotation reduces the deletions, but the replacement column is otherwise arbitrary. The argument does not rule out nonlocal 26-lane constructions.

Replay (Node):

~~~js
{
const pc=new Uint8Array(512);for(let i=1;i<512;i++)pc[i]=pc[i>>1]^(i&1);
const rot=x=>(x<<1&511)|(x>>8), O=[],seen=new Set();
for(let a=1;a<512;a++)if(!seen.has(a)){let b=a,L=[];do{L.push(b);seen.add(b);b=rot(b);}while(b!==a);O.push(L);}
const order=O.map((_,i)=>i).sort((a,b)=>O[b].length-O[a].length);
const W=O.map(L=>Uint8Array.from({length:255},(_,i)=>L.reduce((p,a)=>p+(!(a&1)&&pc[a&(2*(i+1))]),0)));
const count=Array(255).fill(0),X=[],good=[];
function walk(j,n){
 if(n===27){if(Math.min(...count)>=6)good.push(X.slice());return;}
 for(let k=j;k<order.length;k++){
  const i=order[k],m=n+O[i].length;if(m>27)continue;X.push(i);
  for(let u=0;u<255;u++)count[u]+=W[i][u];walk(k+1,m);for(let u=0;u<255;u++)count[u]-=W[i][u];X.pop();
 }
}walk(0,0);
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;};
const hist={}, families=[];
for(const G of good){const L=G.flatMap(i=>O[i]),reps=G.map(i=>O[i][0]),data=[];
 for(const rm of reps){
  const columns=L.filter(x=>x!==rm),N=columns.length;
  const D=Array.from({length:512},(_,x)=>columns.reduce((s,v,i)=>s|(pc[x&v]<<i),0));
  const min=Math.min(...D.slice(1).map(pop));const P=new Int16Array(9),eligible=[];
  if(min>=7)for(let a=1;a<512;a++){
    if(pop(D[a])<7||pop(D[a])>9)continue;
    const z=~D[a];if(D.every((w,b)=>!b||b===a||pop(w&z)>=6)){
      eligible.push(a);let t=a;while(t&&P[31-Math.clz32(t)])t^=P[31-Math.clz32(t)];if(t)P[31-Math.clz32(t)]=t;
    }
  }
  const rank=P.filter(a=>a).length;hist[rank]=(hist[rank]??0)+1;data.push([rm,min,eligible.length,rank]);
 }
 families.push([reps,data]);
}
if(good.length!==12||String(Object.keys(hist))!=="3"||hist[3]!==36||families.some(x=>x[1].some(y=>y[1]!==7||y[2]!==3)))throw Error("one-deletion census");
console.log({parents:good.length,hist,families});
}
{
const pc=new Uint8Array(512);for(let i=1;i<512;i++)pc[i]=pc[i>>1]^(i&1);
const rot=x=>(x<<1&511)|(x>>8), O=[],seen=new Set();
for(let a=1;a<512;a++)if(!seen.has(a)){let b=a,L=[];do{L.push(b);seen.add(b);b=rot(b);}while(b!==a);O.push(L);}
const order=O.map((_,i)=>i).sort((a,b)=>O[b].length-O[a].length);
const W=O.map(L=>Uint8Array.from({length:255},(_,i)=>L.reduce((p,a)=>p+(!(a&1)&&pc[a&(2*(i+1))]),0)));
const count=Array(255).fill(0),X=[],good=[];
function walk(j,n){
 if(n===27){if(Math.min(...count)>=6)good.push(X.slice());return;}
 for(let k=j;k<order.length;k++){
  const i=order[k],m=n+O[i].length;if(m>27)continue;X.push(i);
  for(let u=0;u<255;u++)count[u]+=W[i][u];walk(k+1,m);for(let u=0;u<255;u++)count[u]-=W[i][u];X.pop();
 }
}walk(0,0);
const pop=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;};

function allow(rows){
 const need=[];for(let a=1;a<512;a++){const w=pop(rows[a]);if(w<6)return null;if(w===6)need.push(a);}
 return need;
}
const tstat={pairOrbits:0,ambientPairs:0,ambientExtensions:0,hist:{},max:0,witness:null};
for(const G of good){const L=G.flatMap(i=>O[i]),N=L.length, LS=new Set(L),ds=new Set();
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++){
  const x=L[i],y=L[j],key=(a,b)=>Math.min(a,b)*512+Math.max(a,b);
  if(ds.has(key(x,y)))continue;let u=x,v=y;for(let h=0;h<9;h++){ds.add(key(u,v));u=rot(u);v=rot(v);}
  tstat.pairOrbits++;
  const K=L.filter((_,q)=>q!==i&&q!==j),D=Array.from({length:512},(_,x)=>K.reduce((s,v,i)=>s|(pc[x&v]<<i),0)),need=allow(D);
  if(!need)continue;
  const ext=[];for(let a=1;a<512;a++)if((!LS.has(a)||a===x||a===y)&&need.every(b=>pc[a&b]))ext.push(a);
  if(!ext.length)continue;tstat.ambientPairs++;tstat.ambientExtensions+=ext.length;
  const cand=[];
  for(let a=1;a<512;a++){
   const w=pop(D[a]);if(w<6||w>9)continue;
   const z=~D[a],A=[];let ok=true;
   for(let b=1;b<512;b++)if(b!==a){const n=pop(D[b]&z);if(n<5){ok=false;break;}if(n===5)A.push(b);}
   if(ok)cand.push([a,w,A]);
  }
  for(const x2 of ext){
   const P=new Int16Array(9);
   for(const [a,w,A] of cand){const v=pc[x2&a];if(w+v<7||w+v>9||(A.length&&(v||!A.every(b=>pc[x2&b]))))continue;
    let t=a;while(t&&P[31-Math.clz32(t)])t^=P[31-Math.clz32(t)];if(t)P[31-Math.clz32(t)]=t;
   }
   const rank=P.filter(x=>x).length;tstat.hist[rank]=(tstat.hist[rank]??0)+1;
   if(rank>tstat.max){tstat.max=rank;tstat.witness={parent:G.map(i=>O[i][0]),deleted:[x,y],added:x2,rank};}
  }
 }
}
if(tstat.pairOrbits!==468||tstat.ambientExtensions!==152256||String(Object.values(tstat.hist))!=="48630,80994,20334,2292,6")throw Error("two-delete-one-add census");console.log(tstat);
}
~~~
