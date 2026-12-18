# Exact worst integer-flow premium in the three-switch Petersen chart

The [three-crossing double-triple switch chart](https://github.com/eliottcassidy2000/math/blob/ae11f00a7370f14368d403cf021c1e0f81a7d8d4/research/hardy-petersen-double-triple-minimum-crossings-and-three-switch-energy.md) gives a real quadratic minimum and an index-13,689 congruence for attaining it integrally. The full **additive** price of an integer current is now exact:
```
0 ≤ E_integer(m) − E_real(m) ≤ 1394/351.
```
The upper bound is attained on 12 of the 13,689 classes, including m=(0,0,17) in the original crossing orientation. The full spectrum of premiums has 353 distinct values. This is the unit-segment model, not a claim about arbitrary geometric resistances.

## Reduction and certificate

Write f*(m) for the grounded-potential gradient, with integer denominators dividing 351. For any feasible integral current f the energy excess is exactly ∥f−f*∥² by orthogonality to zero-divergence flows. Translating m by a mark with integral f*(m) bijects the nearest-current problem by an integer translate. It therefore suffices to enumerate the following four independent residues of m=(x,y,z):
```
x−y mod 13,  x+z mod 13,  x−y mod 3,  z−y−10x mod 27.
```
They are exactly the previously established compatibility quotient. Set x=0 and construct y,z by CRT to represent every class.

The replay starts with the nearest integer on each oriented edge, routes the remaining divergence by shortest paths in the marginal-cost residual graph, and then independently certifies the final result. At current f on an edge with target f* and residual numerator v=351(f−f*), the costs of increasing or decreasing by one unit, in units of 351 times squared-energy difference, are 351+2v and 351−2v. The final residual graph has no negative cycle, checked by Bellman relaxation from zero at every vertex, and final divergence is checked from the actual returned currents. Any other integer current of the same divergence differs by a balanced signed multiset of edges; decompose it into directed cycles. Convexity bounds its energy difference below by the sum of the corresponding first-unit marginal costs, and each cycle has nonnegative cost. Thus these two final checks certify exact optimality, independently of the heuristic used to propose each current.

The largest squared numerator is 489294, and dividing by 351² gives 1394/351.

## Exact replay (Node.js)

Run the [previous switch-chart replay](https://github.com/eliottcassidy2000/math/blob/ae11f00a7370f14368d403cf021c1e0f81a7d8d4/research/hardy-petersen-double-triple-minimum-crossings-and-three-switch-energy.md) through the 3-by-3 Gram check. Append:

```js

const occ=E.map(([a,b])=>S[a].map((x,j)=>Number(x-S[b][j]))), den=351;
const A2=E.map(e=>e[0]), B2=E.map(e=>e[1]);
const dist=new Int32Array(16),par=new Int16Array(16),origin=new Int16Array(16);
const fr=new Int32Array(E.length),x=new Int32Array(E.length),err=new Int32Array(16);
const HIST=new Map();
let best=-1,samples=[],work=0,detMax=0;
const MOD=(x,p)=>(x%p+p)%p;
for(let aa=0;aa<13;aa++)for(let bb=0;bb<13;bb++)for(let c=0;c<3;c++)for(let d0=0;d0<27;d0++){
 let y=MOD(-aa,13);while(MOD(-y,3)!==c)y+=13;
 let z=bb;while(MOD(z-y,27)!==d0)z+=13;
 err.fill(0);err[12]=y;err[13]=-y;err[14]=z;err[15]=-z;
 for(let j=0;j<E.length;j++){
  fr[j]=occ[j][1]*y+occ[j][2]*z;
  x[j]=Math.round(fr[j]/den);err[A2[j]]-=x[j];err[B2[j]]+=x[j];
 }
 let pos=0;for(const h of err)if(h>0)pos+=h;
 for(let step=0;step<pos;step++){
  dist.fill(1e9);par.fill(-1);for(let i=0;i<16;i++)if(err[i]>0){dist[i]=0;origin[i]=i;}
  for(let k=0;k<16;k++){
   let q=false;
   for(let j=0;j<E.length;j++){
    const a=A2[j],b=B2[j],e=den*x[j]-fr[j];
    const ff=dist[a]+den+2*e, bb=dist[b]+den-2*e;
    if(ff<dist[b]){dist[b]=ff;par[b]=2*j;origin[b]=origin[a];q=true;}
    if(bb<dist[a]){dist[a]=bb;par[a]=2*j+1;origin[a]=origin[b];q=true;}
   }
   if(!q)break;if(k===15)throw Error("negative cycle");
  }
  let v=-1;for(let i=0;i<16;i++)if(err[i]<0&&(v<0||dist[i]<dist[v]))v=i;
  const p=origin[v];if(err[p]<=0)throw Error("bad parent");
  err[v]++;err[p]--;
  for(let t=0;v!==p;t++){
    if(t>=16||par[v]<0)throw Error("broken path");
    const k=par[v],j=k>>1,d=k&1;if(d){x[j]--;v=B2[j];}else{x[j]++;v=A2[j];}
  }
 }
 err.fill(0);
 for(let j=0;j<E.length;j++){err[A2[j]]+=x[j];err[B2[j]]-=x[j];}
 if(err.some((v,i)=>v!==(i===12?y:i===13?-y:i===14?z:i===15?-z:0)))throw Error("final divergence");
 dist.fill(0);
 for(let k=0;k<16;k++){
  let q=false;
  for(let j=0;j<E.length;j++){
   const a=A2[j],b=B2[j],v=den*x[j]-fr[j];
   const ff=dist[a]+den+2*v,bb=dist[b]+den-2*v;
   if(ff<dist[b]){dist[b]=ff;q=true;}
   if(bb<dist[a]){dist[a]=bb;q=true;}
  }
  if(!q)break;if(k===15)throw Error("final negative cycle");
 }

 work+=pos;
 const e=x.reduce((s,h,i)=>s+(den*h-fr[i])**2,0);
 if(e>best){best=e;samples=[];}
 if(e===best&&samples.length<10)samples.push([aa,bb,c,d0,y,z]);
 HIST.set(e,(HIST.get(e)??0)+1);
}
if(best!==489294||HIST.get(best)!==12||HIST.size!==353||!samples.some(q=>q[4]===0&&q[5]===17))throw Error("census");
console.log({best,samples,work,mult:HIST.get(best),hist:HIST.size});

```
