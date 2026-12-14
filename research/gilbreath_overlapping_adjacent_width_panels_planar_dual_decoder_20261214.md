# Two adjacent interval widths admit an exact planar parity-budget decoder

The [signed prefix-cut dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/be2ee81e3f6edd07272ce2b133fca8581f7c0e11/cards/marked-ray-escape/gilbreath-overlapping-band-prefix-cut.md) makes the minimum support allowed by arbitrary overlapping parity reads NP-hard in general. Laminar panels are not the whole tractable range: **one may read any overlapping selection of intervals of lengths w and w+1**, for any fixed w≥2, with any nonnegative per-driver weights. The exact optimum, a witness, and the set of drivers required in every optimum are computable by planar dual matching. The same statement holds for lengths w and w−1 (use the other lattice diagonal), and point constraints on individual drivers can be included. These need not be laminar and can cross in the usual representation above a line.

## Helical planar embedding

Use prefix parity z_i with z_0=0 and mark x_i=z_(i−1) XOR z_i. Put an edge between i−1 and i for each driver, preferring equality with cost w_i if violated. An interval equation becomes a hard signed edge between its endpoints. First check the hard equations for consistency by propagating relative parities. Give every hard edge penalty greater than the sum of all driver weights; no optimum can now violate a hard edge, since a consistent assignment costs at most that sum. Identical width-one links can use parallel edges drawn together. Any constraint with inconsistent parity is rejected rather than paid.

Take the triangular lattice on Z² with undirected steps (1,0), (0,1), and (1,1), and quotient the plane by translation by (w,−1). This is a cylinder, which embeds in the plane. The vertex label i=a+wb identifies the quotient exactly. The three lattice steps become index jumps **1,w,w+1**. Thus the path and all the selected hard edges lie on a planar graph, before contracting any ties. To handle w−1 instead of w+1 use the diagonal (−1,1). The globally fixed first prefix parity removes only the overall complement symmetry, not any possible vector of driver discrepancies.

## Dual matching, and which drivers are compulsory

In the embedded graph let s_e be the preferred XOR and define T as the faces whose boundary XOR of s_e is 1, including the exterior face. Let x_e say whether an edge preference is violated. A candidate violation set comes from a vertex labeling iff it gives the same boundary XORs as s_e. Necessity is telescoping; sufficiency follows because facial walks generate the binary cycle space, so s XOR x is a cut. The edges x in the dual therefore form a T-join: the vertices with odd degree are exactly T. A primal bridge appears twice on its face and gives a dual loop, which creates no spurious terminal.

The minimum weight T-join is the minimum pairing of the terminals by shortest-path distances in the dual. Every T-join decomposes into such paths plus cycles, and conversely XOR of pairing paths can only remove duplicated nonnegative costs. A polynomial weighted matching algorithm on this terminal graph proves tractability and recovers a witness by propagation from z_0. This is the classical [planar spin-glass duality of Barahona](https://doi.org/10.1088/0305-4470/15/10/028), used here **after** proving planarity for the crossing width family. To test if an individual driver is required in every minimum certificate, delete its dual edge and reoptimize; if the cost increases or the constraints become infeasible, it was required. To test whether it can occur in any optimum, force the edge, toggle the two incident terminal parities (no change for a loop), remove the edge, and add its cost to the optimum of that reduced problem.

At w=4 on eight drivers, the included crossing transcript has four frustrated faces and exact minimum weighted paid support **7**, which agrees with brute force. The two widths have ordinary interval crossings even among the width-four reads. The replay checks 1,100 signed weighted cases by brute force and by the dual matching formula. Its little matching routine uses a subset recursion only for verification; the complexity claim uses polynomial matching. This is a read-budget reduction given the observed parities, not a bound on prime signs or on the actual Gilbreath wall.

## Transfer

The [tiling and duality atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/curvature-and-duality/README.md) distinguishes incidence from a geometric embedding. Here the chronological line hides a cylindrical triangular tiling. Read width, not the count of visually crossing chords, supplies the planar embedding and lets a cycle obstruction become a matching problem.

```js
function solve(n,w,edges,sign,wgt){
 const adj=Array.from({length:n+1},()=>[]),aft=[1,w+1,w,-1,-w-1,-w],f=[];
 edges.forEach(([u,v],e)=>{adj[u].push([v-u,2*e]);adj[v].push([u-v,2*e+1]);});
 for(const a of adj)a.sort((x,y)=>aft.indexOf(x[0])-aft.indexOf(y[0]));
 const next=[];
 for(const a of adj)for(let i=0;i<a.length;i++)next[a[i][1]^1]=a[(i+1)%a.length][1];
 let nf=0;
 for(let i=0;i<next.length;i++)if(f[i]===undefined){let j=i;do {f[j]=nf;j=next[j];}while(j!==i);nf++;}
 if(nf!==edges.length-n+1)throw Error("not planar rotation");
 const dist=Array.from({length:nf},(_,i)=>Array.from({length:nf},(_,j)=>i===j?0:1e8)),fr=Array(nf).fill(0);
 for(let e=0;e<edges.length;e++){
  const a=f[2*e],b=f[2*e+1];fr[a]^=sign[e];fr[b]^=sign[e];dist[a][b]=dist[b][a]=Math.min(dist[a][b],wgt[e]);
 }
 for(let k=0;k<nf;k++)for(let i=0;i<nf;i++)for(let j=0;j<nf;j++)dist[i][j]=Math.min(dist[i][j],dist[i][k]+dist[k][j]);
 const T=Array.from({length:nf},(_,j)=>j).filter(j=>fr[j]),mem=new Map([[0,0]]);
 function match(s){
  if(mem.has(s))return mem.get(s);const first=s&-s,i=31-Math.clz32(first);let z=Infinity;
  for(let k=i+1;k<T.length;k++)if(s&(1<<k))z=Math.min(z,dist[T[i]][T[k]]+match(s^first^(1<<k)));
  mem.set(s,z);return z;
 }
 return {opt:match((1<<T.length)-1),faces:nf,fr:T.length};
}
let seed=201;function rnd(n){seed=(Math.imul(seed,1664525)+1013904223)>>>0;return (seed>>>15)%n;}
let tested=0,fixture;
for(let w=2;w<=6;w++)for(let t=0;t<220;t++){
 const n=w+2+t%7,b=Array.from({length:n+1},()=>rnd(2)),edges=[],sign=[],wg=[];
 for(let i=0;i<n;i++){edges.push([i,i+1]);sign.push(0);wg.push(1+rnd(9));}
 const K=1+wg.reduce((x,y)=>x+y,0);
 for(const len of [w,w+1])for(let i=0;i+len<=n;i++)if(rnd(4)){
  edges.push([i,i+len]);sign.push(b[i]^b[i+len]);wg.push(K);
 }
 const r=solve(n,w,edges,sign,wg);let opt=Infinity;
 for(let z=0;z<(1<<n);z++){
  let cost=0;
  for(let j=0;j<edges.length;j++){
   const [u,v]=edges[j];if((((z<<1)>>u)^((z<<1)>>v)^sign[j])&1)cost+=wg[j];
   if(cost>=opt)break;
  }
  opt=Math.min(opt,cost);
 }
 if(r.opt!==opt||opt>=K)throw Error(JSON.stringify({w,n,r,opt}));
 if(!fixture&&w===4&&n===8&&r.opt>0)fixture={w,n,edges,sign,weights:wg,r};
 tested++;
}
console.log({tested,fixture});
```
