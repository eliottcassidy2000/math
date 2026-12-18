# Sharp integer energy excess for the three Petersen switches

[Hardy's three-switch calculation](https://github.com/eliottcassidy2000/math/blob/ae11f00a7370f14368d403cf021c1e0f81a7d8d4/research/hardy-petersen-double-triple-minimum-crossings-and-three-switch-energy.md) computes the unit-resistor real energy and characterizes when its optimum is already integral. Here the next question is quantitative: **how much extra energy is required on charges that fail the carry test?**

For every integral charge triple the minimum integer-flow energy minus the minimum real-flow energy is in
```
[0, 1394/351].
```
The upper endpoint is sharp, occurs in exactly twelve of the 13,689 charge classes, and is attained, for instance, by (x,y,z)=(0,0,17). At that charge the best integer energy is 442 and the real energy is 153748/351. The classification is on the unit-resistor split graph, not on resistances given by actual drawn lengths. In particular it is not transferred from the [metric sign-change chart](https://github.com/eliottcassidy2000/abstract-structures/blob/af31d612029bdcc3b5ad5eb1e8417f81143ca04e/abstract-concepts/petersen-geometric-crossing-transfer-sign-change.md).

## Why finitely many charge classes suffice

The excess is the squared distance from the real optimum to a coset of the integer cycle lattice. If the charge is shifted by any charge for which the real optimum is integral, translating by that optimal flow maps the integer feasible sets bijectively. The real optima translate by the same flow, by linearity, and the excess is unchanged: the real optimal flow is orthogonal to all circulations, so subtracting its energy leaves exactly the squared discrepancy.

In Hardy's signs his two congruences can be packaged as
```
x−y = 0 mod 39,
z−y−37x = 0 mod 351.
```
Indeed 37≡10 mod 27 and 37≡11 mod 13, so under x=y mod 13 the second expression is z+x mod 13. Thus (x,y,z)=(0,y,y+b) with 0≤y<39 and 0≤b<351 gives one exact representative per class.

## Exact integer minimization

Orient the split edges as listed below. Start from any integer flow with the right charges; tree back-substitution gives one after rounding the non-tree currents. At a current g on an edge, adding one unit along its orientation has marginal energy 2g+1; adding one unit backward has marginal energy 1−2g. A negative directed residual cycle lowers the integer energy. If no such cycle remains, the current is optimal: the difference to any other integer feasible flow decomposes into directed unit cycles, and convexity makes the later marginal cost in the same direction only larger. This provides an exact differential certificate, rather than selecting the flow whose coordinates are simply individually nearest to the real optimum.

At (0,0,17) an optimal current in edge order is
```
5,0,−2,−1,−2,−7,−5,−1,−3,2,2,1,1,−1,−1,3,3,−7,10,9,−8.
```
For the forward residual arc u→v, its marginal cost is at least D_v−D_u, and similarly in reverse, with the following integer dual potentials:
```
D = (−37,−26,−25,−19,−15,−24,−28,−33,−27,−26,−32,−25,−27,−20,−52,0).
```
The inequalities telescope on any cycle and prove the lower bound 442 independently of the full replay. Among all classes one has zero excess and twelve have the maximum. Thus testing compatibility alone does not measure the price of a failed lift, but here the price is bounded independently of the size of the charges.

## Exact replay (JavaScript)

All stored costs and numerators fit exactly in the integer part of a JavaScript Number. The arrays describe the split network and the two potential columns needed for the chosen representatives, in units of 1/351; a Laplacian multiplication checks them. The full split graph has sixteen vertices; the charged pairs are (10,11),(12,13),(14,15).
```js
const E=[[0,9],[1,9],[2,6],[2,8],[3,5],[3,7],[4,9],[5,8],[6,7],
 [0,10],[10,8],[1,11],[11,5],[1,12],[12,6],[2,13],[13,4],
 [0,14],[14,7],[3,15],[15,4]];
const S=[[58,374],[166,266],[-15,258],[50,193],[-50,158],[66,240],
 [131,292],[84,339],[32,274],[58,266],[45,324],[116,253],
 [324,279],[-208,208],[71,532],[0,0]], N=16,d=351;
const L=Array.from({length:N},()=>[0,0]);
for(const [u,v] of E)for(let j=0;j<2;j++){let f=S[u][j]-S[v][j];L[u][j]+=f;L[v][j]-=f;}
for(let i=0;i<N;i++)for(let j=0;j<2;j++)
 if(L[i][j]!==(i===12+2*j?d:i===13+2*j?-d:0))throw Error("real potential");

const T=Array(N).fill(null), order=[15];T[15]=[-1,-1];
for(let u of order)for(let e=0;e<E.length;e++)if(E[e].includes(u)){
 const v=E[e][0]^E[e][1]^u;if(!T[v]){T[v]=[u,e];order.push(v);}
}
const ts=new Set(T.map(x=>x[1])), dist=new Int32Array(N),pred=new Int8Array(N);
let max=-1, top=0, zero=0,sum=0;
for(let y=0;y<39;y++)for(let b=0;b<351;b++){
 const z=y+b,p=S.map(([c,f])=>c*y+f*z),g=new Int32Array(E.length),B=new Int32Array(N);
 B[12]=y;B[13]=-y;B[14]=z;B[15]=-z;
 for(let e=0;e<E.length;e++)if(!ts.has(e)){
  const [u,v]=E[e],h=Math.round((p[u]-p[v])/d);g[e]=h;B[u]-=h;B[v]+=h;
 }
 for(let i=N-1;i>=1;i--){const v=order[i],[u,e]=T[v];g[e]=B[v]*(E[e][0]===v?1:-1);B[u]+=B[v];}
 if(B[15])throw Error("tree");
 for(;;){
  dist.fill(0);let t=-1;
  for(let j=0;j<N;j++){
   t=-1;
   for(let e=0;e<E.length;e++){
    const [u,v]=E[e],c=2*g[e];
    if(dist[v]>dist[u]+c+1){dist[v]=dist[u]+c+1;pred[v]=e;t=v;}
    if(dist[u]>dist[v]-c+1){dist[u]=dist[v]-c+1;pred[u]=e;t=u;}
   }
   if(t<0)break;
  }
  if(t<0)break;
  const src=i=>E[pred[i]][0]^E[pred[i]][1]^i;
  for(let j=0;j<N;j++)t=src(t);
  const start=t;let cost=0,n=0;
  do{const e=pred[t],p0=src(t),s=E[e][1]===t?1:-1;
    cost+=2*g[e]*s+1;g[e]+=s;t=p0;if(++n>N)throw Error("cycle");
  }while(t!==start);
  if(cost>=0)throw Error("non-improving cycle");
 }
 const q=g.reduce((s,x)=>s+x*x,0)*d-532*(y*y+z*z)-142*y*z;
 if(q<0)throw Error("real lower bound");
 if(q>max){max=q;top=0;}if(q===max)top++;if(!q)zero++;sum+=q;
}
if(max!==1394||top!==12||zero!==1||sum!==10704096)throw Error("census");
```
