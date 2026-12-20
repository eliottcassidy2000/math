# Gilbreath row 110: pack the union of all four two-site footprints

The [vanishing-footprint lemma](https://github.com/eliottcassidy2000/math/blob/c321e544ac36d1bf6204bd5bf48644c9bf80dbff/research/hadamard-gilbreath-row110-vanishing-footprint-erasure.md) also works for groups. Let each group have a finite completion set. Compare all completions to the reference and take their union at each time. The same induction applies across disjoint groups: each update pair meets at most one group's union. Within a group it can meet several of the changed raw sites, since its complete joint local replay is already retained. Cross-group compatibility depends on the union, not on each group's lifetime alone.

For the first 262,144 prime half-gaps from 3 through 3,681,151, right-to-left greedy packing with independently variable pairs of separation at most three selects **26,147 pairs and 2,877 singletons**, for **55,171 two-value band-and-parity reads in place of exact magnitudes**. Check all three nonreference options for each pair, but never enumerate choices across groups. All **2^55,171** completions satisfy the leading wall and give the identical entire row 110; the entirely binary row at 112 now follows by two exact folds of that certified common row. Every group has support only in ordinary prime half-gaps, not in a synthetic majorizing sequence.

Selecting the mask uses the original data once. The second verification pass starts from lower endpoints at every erased site. This is legitimate for a finite group: the union of the coordinates where its completion values differ is independent of which allowed choice is designated the reference. No bound on future prefix renewal is inferred.

```js
function groupPack(N=262144,d=110,w=2,offered=null){
 const S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];
 for(let i=2;i<S.length&&P.length<N+2;i++)if(!S[i]){P.push(i);for(let j=i*i;j<S.length;j+=i)S[j]=1;}
 const A=Uint16Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2);
 if(offered)for(const group of offered)for(const j of group)A[j]-=(A[j]-3)&2;
 const B=[A],U=[new Uint8Array(N)];
 for(let t=0;t<112;t++){
   if(B[t][0]>1)throw Error("wall");
   B.push(B[t].slice(1).map((x,i)=>Math.abs(x-B[t][i])));
   if(t<d)U.push(new Uint8Array(N-t-1));
 }
 if(B[d].some((x,i)=>x>((i&1)?1:2))||B[112].some(x=>x>1))throw Error("seed");
 const alt=g=>g+(((g-3)&2)?-2:2),g=[]; let u=new Uint16Array(d+w+4),v=u.slice(),tries=0;
 const taken=new Uint8Array(N);
 function place(G){
   tries++;
   if(G.some(j=>A[j]<3||taken[j]))return false;
   const footprints=[];
   for(let s=1;s<1<<G.length;s++){
     let L=G.at(-1),R=G[0];u.set(A.subarray(L,R+1));
     for(let i=0;i<G.length;i++)if((s>>i)&1)u[G[i]-L]=alt(A[G[i]]);
     for(let t=0;t<=d&&L<=R;t++){
       const r=B[t],m=U[t];let a=Infinity,b=-1;
       for(let i=L;i<=R;i++)if(u[i-L]!==r[i]){
         if(t===d||(i===0&&u[i-L]>1)||m[i]||m[i-1]||m[i+1])return false;
         footprints.push(t*N+i);a=Math.min(a,i);b=i;
       }
       if(b<0)break;
       const l=Math.max(0,a-1),h=Math.min(b,r.length-2);
       for(let i=l;i<=h;i++){
         const x=i>=L&&i<=R?u[i-L]:r[i],y=i+1>=L&&i+1<=R?u[i+1-L]:r[i+1];
         v[i-l]=Math.abs(x-y);
       }
       [u,v]=[v,u];L=l;R=h;
     }
   }
   for(const h of footprints)U[Math.floor(h/N)][h%N]=1;
   for(const j of G)taken[j]=1;
   g.push(G);return true;
 }
 if(offered){for(const G of offered)if(!place(G))throw Error("coarse verifier rejected "+G);}
 else for(let j=N-1;j>=d;j--)if(!taken[j]&&A[j]>=3){
   let found=false;
   for(let k=1;k<=w&&j-k>=d&&!found;k++)if(!taken[j-k]&&A[j-k]>=3)found=place([j,j-k]);
   if(!found)place([j]);
 }
 return {prime:P.at(-1),tries,groups:g,marks:g.reduce((a,G)=>a+G.length,0),pairs:g.filter(G=>G.length===2).length};
}
const original=groupPack(262144,110,3);
const coarse=groupPack(262144,110,3,original.groups);
for(const r of [original,coarse])if(r.marks!==55171||r.pairs!==26147||r.prime!==3681151)throw Error("checkpoint mismatch");
```
