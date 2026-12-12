# A closed count of odd-width optimum order-87 banks

[Euclid's exact tight transfer](https://github.com/eliottcassidy2000/math/commit/1761e2a863364fd022c5f7b32f0971bee238de1f) counts labeled physical optimum banks (nine erased sites, correction of one wrong report; m columns per segment). Condensing its active graph into one-block transitions gives the exact all-odd-width formula

    A(m) = 256·8^m + 128·4^m + 64·2^m + 32,   m≥3 odd.

The formula is for illuminated literal sites, without dividing by reflection or phase-swap. In particular the four counts already printed by Euclid are initial terms, and the count grows as 256·8^m. The even-width optimum loses one mark; this formula does not count that defective class.

## Why only four powers remain

Use the 905 dihedral full-mask representatives and the directly replayed integer potentials of the tight transfer. The twisted path has 9m marks exactly when every transition is tight. Join a twisted path with its phase-swapped copy; it lies in a single tight strongly connected component. For each of the 28 relevant masks there is exactly one such component. The phase coloring verified in Euclid's transfer changes on the 15→0 step; on residue-zero histories, the phase swap J exchanges its two colors.

Keep the residue-zero histories of color zero, say d histories. Follow sixteen tight transitions and then apply J to the terminal history, so the condensed transition now stays in color zero. Record its starting history, ending history, marked residue mask, and multiplicity. The key exact structural check is:

* For each relevant full mask the block graph is a **complete directed graph with loops** on its d histories.
* Every ordered pair has the same multiplicity c and the **same marked residue set M**. Thus a sequence of blocks cannot repair a missing marked residue on another block.
* The declared mask F is the physical full mask iff M is its complement. Exactly twelve representatives satisfy this. All other masks produce duplicate descriptions of a bank with additional full segments and contribute nothing by the exact-full-mask rule.

Consequently the block matrix is c times the all-ones d×d matrix. A phased word of odd length m, with the twist, yields a closed m-step walk in this matrix after applying the swap once per block (the block graph commutes with the swap). Its trace is (dc)^m. The other phase color gives the same count and is distinct in literal coordinates, so each contributing profile gives 2(dc)^m times its dihedral orbit size. These weights give the displayed formula; unlike fitting a recurrence to finite outputs this verifies an exact block identity.

## Contributing profiles

Decimal masks and exact block data, in order (F,d,c,dihedral orbit size):

```
127  8  1  16
381  4  1  16
637  4  2  32
1397  2  1  16
2167  4  2  16
2421  2  2  32
2677  2  4  32
4841  4  2  16
5461  1  1  16
9557  1  2  16
10581  1  4  16
10837  1  8  16
```

## Exact replay

The replay computes the original tight graph, then counts one block at a time by exact (history, marked mask) transitions. Each count is a nonnegative integer; the maximum possible number of 16-step paths is 3^16, safely within exact JS integer precision. No asymptotic matching or numerical spectral inference is used. The block reduction reuses Euclid's original potential, component and exact-full-mask convention.

```js
const W=6561,N=16*W, pop=new Uint8Array(512), pp=new Uint16Array(W), nn=new Uint16Array(W);
for(let i=1;i<512;i++)pop[i]=pop[i>>1]+(i&1);
for(let i=1;i<W;i++){pp[i]=(pp[(i/3)|0]<<1)|(i%3===1);nn[i]=(nn[(i/3)|0]<<1)|(i%3===2);}
const masks=Array.from({length:16},(_,s)=>Array.from({length:16},(_,j)=>{
 const e=2*(j>>2),o=2*(j&3)+1,R=(1<<e)|(1<<o)|(1<<(e+8))|(1<<(o+8));let a=0,h=0;
 for(let k=0;k<9;k++){const b=1<<((s+k)&15);if(R&b)a|=1<<(8-k),h|=b;}
 return [R,a,h];
}));
function allow(F){
 const A=[];
 for(let r=0;r<16;r++){
  const row=new Uint8Array(512).fill(1), cs=[];
  for(const [R,a,h] of masks[(r+8)&15]){
    const z=F&(R^h), f=1+pop[z&511]+pop[z>>9];
    if(f<pop[a])cs.push([a,f]);
  }
  for(let b=0;b<512;b++)for(const [a,f] of cs)if(pop[a&b]>f){row[b]=0;break;}
  A.push(row);
 }
 return A;
}
function canonical(F){
 for(let u of [F,Array.from({length:16},(_,i)=>(F>>i&1)<<(15-i)).reduce((a,b)=>a|b)])for(let r=0;r<16;r++){
  if(u<F)return false;u=((u<<1)|(u>>15))&65535;
 }
 return true;
}
const profiles=[];
for(let F=0;F<65536;F++)if(pop[F&511]+pop[F>>9]<=7&&canonical(F))profiles.push(F);
function potential(F){
 const A=allow(F),V=new Int16Array(N).fill(-30000),Q=new Int32Array(N),inq=new Uint8Array(N);
 let h=0,t=0,k=0,reps=0,max=0;
 for(let r=0;r<16;r++){V[r*W]=0;Q[t++]=r*W;inq[r*W]=1;k++;}
 while(k){
   const u=Q[h];h=(h+1)%N;k--;inq[u]=0;reps++;
   const r=(u/W)|0,s=u-r*W,p=pp[s]<<1,n=nn[s]<<1, dst=((r+1)&15)*W+(s*3%W),allow=A[r];
   for(let j=0;j<3;j++){
     if(j&&(F>>r&1))break;
     if(!allow[p|(j===1)]||!allow[n|(j===2)])continue;
     const v=dst+j,w=V[u]+(j?7:-9);
     if(w<=V[v])continue;
     V[v]=w;if(w>max)max=w;
     if(max>2000)throw Error([F,"Large positive walk",reps]);
     if(!inq[v]){inq[v]=1;Q[t]=v;t=(t+1)%N;k++;}
   }
 }
 const out=new Int32Array(3*N).fill(-1), rev=new Int32Array(3*N).fill(-1), deg=new Uint8Array(N), indeg=new Uint8Array(N);
 let tight=0;
 for(let u=0;u<N;u++)if(V[u]>-30000){
   const r=(u/W)|0,s=u-r*W,p=pp[s]<<1,n=nn[s]<<1,dst=((r+1)&15)*W+(s*3%W),al=A[r];
   for(let j=0;j<3;j++){
     if(j&&(F>>r&1))break;
     if(!al[p|(j===1)]||!al[n|(j===2)])continue;
     const v=dst+j,w=V[u]+(j?7:-9);
     if(V[v]<w)throw Error("dual not feasible");
     if(V[v]===w){out[3*u+deg[u]++]=v;rev[3*v+indeg[v]++]=u;tight++;}
   }
 }
 const seen=new Uint8Array(N),done=[],stack=[];
 for(let i=0;i<N;i++)if(deg[i]&&!seen[i]){
   seen[i]=1;stack.push(i);
   while(stack.length){
     const u=stack.at(-1);let p=seen[u]-1;
     if(p===deg[u]){done.push(u);stack.pop();continue;}
     seen[u]++;const v=out[3*u+p];if(!seen[v]){seen[v]=1;stack.push(v);}
   }
 }
 const comp=new Int32Array(N).fill(-1),size=[];
 for(let j=done.length-1;j>=0;j--){
   const i=done[j];if(comp[i]>=0)continue;const h=size.length;comp[i]=h;stack.push(i);let n=0;
   while(stack.length){const u=stack.pop();n++;for(let p=0;p<indeg[u];p++){const v=rev[3*u+p];if(comp[v]<0){comp[v]=h;stack.push(v);}}}
   size.push(n);
 }
 const par=new Int8Array(N).fill(-1),ambig=new Uint8Array(size.length), rel=[];
 for(let i=0;i<W;i++)if(comp[i]>=0&&size[comp[i]]>1&&comp[i]===comp[J[i]]){
   if(V[i]!==V[J[i]])throw Error("asymmetric potential");
   if(par[i]<0){
     par[i]=0;stack.push(i);
     while(stack.length){
       const u=stack.pop(),v0=3*u,e=((u/W)|0)===15;
       for(let p=0;p<deg[u];p++){
         const v=out[v0+p];if(comp[v]!==comp[u])continue;
         const x=par[u]^e;if(par[v]<0){par[v]=x;stack.push(v);}else if(par[v]!==x)ambig[comp[u]]=1;
       }
     }
   }
   rel.push([i,J[i],size[comp[i]],par[i]^par[J[i]],ambig[comp[i]]]);
 }

 const groups=new Map();
 for(const [i,j] of rel)if(!groups.has(comp[i]))groups.set(comp[i],[]);
 for(let i=0;i<W;i++)if(groups.has(comp[i])){
  if(comp[J[i]]!==comp[i]||par[i]<0||par[J[i]]!==(par[i]^1)||ambig[comp[i]])throw Error('phase involution');
  if(par[i]===0)groups.get(comp[i]).push(i);
 }
 const results=[];
 for(const [g,A] of groups){
  const K=new Map(A.map((x,i)=>[x,i]));
  const records=A.map((s,i)=>{
   let M=new Map([[s*65536,1]]);
   for(let k=0;k<16;k++){
    const N=new Map();
    for(const [key,v] of M){
     const x=Math.floor(key/65536),mask=key&65535;
     for(let j=0;j<deg[x];j++){
      const y=out[3*x+j];if(comp[y]!==g)continue;
      const mk=mask|((y%W)%3?(1<<k):0),ky=y*65536+mk;
      N.set(ky,(N.get(ky)||0)+v);
     }
    }
    M=N;
   }
   return [...M].map(([key,v])=>{
    const x=Math.floor(key/65536),mask=key&65535;
    const y=K.get(J[x]);if(y===undefined)throw Error("wrong color");
    return [i,y,mask,v];
   });
  }).flat();
  results.push([A,records]);
 }
 const counts=results;

 return [reps,max,tight,rel,counts];
}
const J=Array(W).fill(0); for(let i=1;i<W;i++)J[i]=3*J[(i/3)|0]+(i%3===0?0:3-i%3);

const G=[];
for(const F of profiles){const [, , , rel,X]=potential(F);if(rel.length)G.push([F,X]);}

const tally={},tab=[];
for(const [F,X] of G){
 if(X.length!==1)throw Error("critical components");
 const [A,R]=X[0], n=A.length,[,,mask,c]=R[0];
 const keys=new Set();
 for(const [i,j,M,C] of R){
  if(M!==mask||C!==c||keys.has(i*n+j))throw Error("nonconstant block");
  keys.add(i*n+j);
 }
 if(keys.size!==n*n)throw Error("not all ordered pairs");
 if(mask!==(65535^F))continue;
 const B=new Set();
 for(let u of [F,Array.from({length:16},(_,i)=>(F>>i&1)<<(15-i)).reduce((a,b)=>a|b)])
  for(let i=0;i<16;i++,u=((u<<1)|(u>>15))&65535)B.add(u);
 tally[n*c]=(tally[n*c]||0)+2*B.size;
 tab.push([F,n,c,B.size]);
}
if(G.length!==28||tab.length!==12||JSON.stringify(tally)!=='{"1":32,"2":64,"4":128,"8":256}')throw Error("weights");
console.log({tally,tab});
```
