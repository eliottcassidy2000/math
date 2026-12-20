# Some exact row-110 reads are unavoidable even with adaptive acquisition

[Euclid's acquisition](https://github.com/eliottcassidy2000/math/blob/f502490f91122fb056f9b8a1bc85cb05ceddbbfc/research/euclid-gilbreath-row110-online-live-frontier-eight-patches.md) shows how to skip reads without viewing them first. The dual question is which sets of allowed alternative inputs force a read on the actual transcript. This follows [Parmenides's 29-read lower bound](https://github.com/eliottcassidy2000/abstract-structures/blob/849784d24f3444009f58ed9873c613608fc3b17d/abstract-concepts/gilbreath-row110-online-query-obstructions.md) in the model with 1 and 2 exact, and separately treats the wide band starting at 1.

**Transcript dual.** Fix the reference tape and the coarse observation promise. Each bad completion has a nonempty support of differences from the reference. The read set of any correct adaptive policy on that reference must hit each support: otherwise the bad completion takes the identical decision-tree path. Conversely, if a read set hits every bad support, its true answers certify the reference output. Thus fixed-instance certificate complexity is the transversal number of the bad-support hypergraph, even though a globally valid online policy may not know the optimal instance-specific choices. Singletons force reads outright. After removing supports they already hit, size-two supports give an ordinary vertex-cover problem. A matching gives a lower bound without claiming that greedy query selection is optimal.

**Finite result.** Require the actual integer row 110 and a safe earlier normalized wall, on the 262,144 half-gaps through prime 3,681,151. Give parity and standard four-wide bands beginning at 1, so {1,3} and {2,4} may vary. There are **31 forced singleton reads** and a greedy bank of **18 pairwise disjoint bad two-site witnesses among all remaining sites**, using separation at most 8. Every correct policy in this product model must make at least **49 exact reads** on the actual instance. For the shifted band convention (1 and 2 exact, bands begin at 3), the same scan gives 20 forced singletons and 10 disjoint pairs, hence at least 30 against that promise.

At indices 104057 and 104063 the raw heights are both 6. Raising either individually to 8 leaves the *entire* integer seed unchanged. Raising both changes odd cell 103959 at row 110 from 1 to 3. All four runs keep the earlier leading wall safe. Thus independent singleton sensitivity misses a joint obstruction that even breaks the weaker odd-binary-lane target. This witness was independently replayed with full rows (original and singleton row checksum 4036362327; joint 1011185285 under multiply-xor by 16777619).

The Cartesian promise does **not** include a known endpoint span, a wheel, or the statement that every completion is a genuine consecutive-prime tape. In particular the exhibited pair changes the endpoint. These lower bounds must not be compared directly to acquisition procedures supplied extra arithmetic observations, and they do not give a lower bound near the current offline or online upper counts.

**All-distance cut for a follow-up.** If a reference-preserving singleton has already died by row τ, it cannot interact with another singleton at distance greater than τ before extinction. Indeed the earliest child whose cone sees both starts is at depth equal to their separation. For two singleton-safe sites, a bad pair at separation d therefore requires both solitary lifetimes to be at least d. This removes far edges rigorously without imposing an arbitrary cutoff. Using that cut and testing every surviving candidate (3,214,550), we found **all 34 bad pairs on singleton-safe sites**, in nine components. Their maximum separation is 15. Solving vertex cover exactly in each component gives cover sizes 2, 1, 3, 2, 4, 1, 1, 3, 1 (sum 18). Hence **49 is the exact optimum against all one- or two-site alternatives**, not just a radius-eight lower bound. Higher-order alternatives are not included; 49 remains only a lower bound for the full query problem.

```js
function lowerBound(N,D,bucket){
const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),p=[];for(let i=2;i<S.length&&p.length<N+2;i++)if(!S[i]){p.push(i);for(let j=i*i;j<S.length;j+=i)S[j]=1;}
const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
for(let t=1;t<=D;t++){const z=R[t-1];R.push(Uint8Array.from({length:z.length-1},(_,i)=>Math.abs(z[i]-z[i+1])));}
if(R.some(r=>r[0]>1))throw Error("baseline");
const delta=i=>((R[0][i]-bucket)&2)?-2:2;
const a=new Int16Array(D+16),b=new Int16Array(D+16);
function witness(h,k=h){
 let i=h,j=k,old=a,next=b;old.fill(0,0,k-h+1);old[0]=delta(h);old[k-h]=delta(k);
 if(h===0&&R[0][0]+old[0]>1)return [0,0,R[0][0]+old[0]];
 for(let t=1;t<=D;t++){
   const lo=Math.max(0,i-1),hi=Math.min(j,N-t-1),r=R[t-1],c=R[t];let l2=Infinity,r2=-1;
   for(let x=lo;x<=hi;x++){
     const g=Math.abs(r[x]+(x>=i&&x<=j?old[x-i]:0)-r[x+1]-(x+1>=i&&x+1<=j?old[x+1-i]:0));
     const u=g-c[x];next[x-lo]=u;
     if((x===0&&g>1)||(t===D&&u))return [t,x,g];
     if(u){l2=Math.min(l2,x);r2=x;}
   }
   if(r2<0)return null;
   for(let x=l2;x<=r2;x++)old[x-l2]=next[x-lo];
   i=l2;j=r2;
 }
 return null;
}
let forced=[],survivors=[],matched=[],near=0,used=new Uint8Array(N),firstProof=null;
for(let i=0;i<N;i++)if(R[0][i]>=bucket){const v=witness(i);if(v)forced.push(i);else survivors.push(i);}
for(let pos=0;pos<survivors.length;pos++){const i=survivors[pos];if(used[i])continue;
  for(let q=pos+1;q<survivors.length&&survivors[q]<=i+8;q++){const j=survivors[q];if(used[j])continue;near++;
    const v=witness(i,j);if(!v)continue;if(firstProof===null)firstProof=[i,j,R[0][i],R[0][j],delta(i),delta(j),...v,R[v[0]][v[1]]];used[i]=used[j]=1;matched.push([i,j]);break;}
}
return {N,D,bucket,prime:p.at(-1),forced:forced.length,singleSafe:survivors.length,pairs:matched.length,near,firstProof,forceExample:forced.slice(0,10),matchExample:matched.slice(0,10)};
}
for(const [bucket,forced,pairs] of [[1,31,18],[3,20,10]]){
 const z=lowerBound(262144,110,bucket);
 if(z.forced!==forced||z.pairs!==pairs)throw Error(JSON.stringify(z));
}
```

```js
function exactLowOrder(N,D){
 const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),p=[];for(let i=2;i<S.length&&p.length<N+2;i++)if(!S[i]){p.push(i);for(let j=i*i;j<S.length;j+=i)S[j]=1;}
 const R=[Uint8Array.from({length:N},(_,i)=>(p[i+2]-p[i+1])/2)];
 for(let t=1;t<=D;t++){const z=R[t-1];R.push(Uint8Array.from({length:z.length-1},(_,i)=>Math.abs(z[i]-z[i+1])));}
 if(R.some(r=>r[0]>1))throw Error("baseline");
 const δ=i=>((R[0][i]-1)&2)?-2:2;
 const a=new Int16Array(2*D+3), b=new Int16Array(2*D+3);
 function life(h,k=h){
  let i=h,j=k;a.fill(0,0,k-h+1);a[0]=δ(h);a[k-h]=δ(k);
  if(h===0&&R[0][0]+a[0]>1)return -1;
  for(let t=1;t<=D;t++){
   const lo=Math.max(0,i-1),hi=Math.min(j,N-t-1),r=R[t-1],c=R[t];let l2=Infinity,r2=-1;
   for(let x=lo;x<=hi;x++){
    const g=Math.abs(r[x]+(x>=i&&x<=j?a[x-i]:0)-r[x+1]-(x+1>=i&&x+1<=j?a[x+1-i]:0));
    const u=g-c[x];b[x-lo]=u;
    if((x===0&&g>1)||(t===D&&u))return -1;
    if(u){l2=Math.min(l2,x);r2=x;}
   }
   if(r2<0)return t;
   for(let x=l2;x<=r2;x++)a[x-l2]=b[x-lo];
   i=l2;j=r2;
  }
  throw Error("unreachable");
 }
 const K=Int16Array.from({length:N},(_,i)=>life(i));
 const F=[],E=[];let attempts=0;
 for(let i=0;i<N;i++){
   if(K[i]<0){F.push(i);continue;}
   for(let j=i+1;j<N&&j-i<=K[i];j++){
     if(K[j]<j-i)continue;attempts++;if(life(i,j)<0)E.push([i,j]);
   }
 }
 const adj=new Map();
 for(const [a,b] of E){if(!adj.has(a))adj.set(a,new Set());if(!adj.has(b))adj.set(b,new Set());adj.get(a).add(b);adj.get(b).add(a);}
 function cover(S){
    if(!S.size)return 0;let u=[...S][0];const copies=x=>new Set([...S].filter(y=>!x.has(y)));
    for(const i of S)if([...adj.get(i)].filter(x=>S.has(x)).length>[...adj.get(u)].filter(x=>S.has(x)).length)u=i;
    const n=[...adj.get(u)].filter(x=>S.has(x));if(!n.length)return cover(copies(new Set([u])));
    return Math.min(1+cover(copies(new Set([u]))),n.length+cover(copies(new Set([u,...n]))));
 }
 const components=[],seen=new Set();
 for(const u of adj.keys())if(!seen.has(u)){const x=[u];seen.add(u);
   for(let i=0;i<x.length;i++)for(const v of adj.get(x[i]))if(!seen.has(v)){seen.add(v);x.push(v);}
   components.push([Math.min(...x),Math.max(...x),x.length,cover(new Set(x))]);
 }
 return {N,D,attempts,F,E,components,total:F.length+components.reduce((a,b)=>a+b[3],0)};
}
const v=exactLowOrder(262144,110);
if(v.F.length!==31||v.E.length!==34||v.components.length!==9||v.total!==49||v.attempts!==3214550||Math.max(...v.E.map(([i,j])=>j-i))!==15)throw Error(JSON.stringify(v));
```
