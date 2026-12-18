# First signed fold of the depth-118 irregular append

The [signed post-giant transport](./hardy-gilbreath-depth118-signed-transport-after-giant.md) computes the change in the next three drivers for the 24-site irregular append bank. Keep the old tape fixed, pick one of its four- or six-mark offset patterns, and scale all new half-gaps by a common real λ≥0. The question is where the entire signed chart first breaks, not how many parity bits it retains. A real scale is a way to describe an exact piecewise-linear layer; integer scales give integer tapes, but need not be legal prime gaps.

## Exact thresholds

The first zero margin in the four-driver chart (the giant and the three following drivers), minimized over the full bank, is:

| Marks | First critical scale λ | Attaining original offsets |
|---|---|---|
| 4 | 41538374868278621028243970633760762 / 274 | 6, 132, 134, 144 |
| 6 | 41538374868278621028243970633760756 / 624 | 6, 114, 116, 132, 134, 144 |

In both banks the first fold is the *last* of the three following drivers, at row h+3 for h marks. It is an actual kink of a recorded output: its formula is the absolute value of its nonzero old baseline minus the displayed denominator times λ. The strict magic-sign interval is λ below the threshold, with the same affine outputs also valid by continuity at equality. The first break at an integer scale is its ceiling (the displayed fractions are nonintegral).

The original giant is still above 90% of its initial height at the four-mark threshold, and above 15/16 at the six-mark threshold, for every layout. Indeed the first driver loses at most 211λ or 283λ, respectively, before the first fold. Thus a downstream sign can flip long before the first height budget is exhausted.

## Why the test is sharp

Let c be the leading column of the triangle of the unscaled half-gap append. All its entries scale by λ, simply by homogeneity of absolute difference. Every comparison in the old-side triangle then has an oriented baseline g>0 and a linear perturbation λ(v·c) as long as the previous signs are unchanged. For each gate with negative slope, compute the largest achievable value of −v·c over the *same* offset bank, not over independent driver choices. The earliest critical scale is the minimum of g over that maximum, comparing rationals by cross multiplication. Before it no gate can change sign. For the attaining layout, the recorded last output reaches zero at the threshold while its predecessors have positive margins, so its absolute value reverses slope.

## Exact replay

```js
const G=[
 332306998946228968225951765070086145n,
 166153499473114484112975882535043073n,
 249230249209671726169463823802564609n,
 207691874341393105141219853168803841n];
const P=[[2,1],[3,2],[5,3],[7,2],[11,4],[13,12],[17,4],[19,10],[23,10],[29,22],[31,22]];
const sites=Array.from({length:144},(_,i)=>i+1).filter(j=>
 P.every(([p,m])=>(Number(2n*G[0]%BigInt(p))+j)%p!==m));
if(sites.length!==24)throw Error("bank");
for(const h of [4,6]){
 let a=G.map(g=>({g,v:Array(h).fill(0)})),gates=[];
 for(let t=0;t<h+3;t++){
  const z=Array(4).fill(null);
  const diff=(u,v,j)=>{
   const raw=u.g-v.g,s=raw>0n?1:-1,g=BigInt(s)*raw;
   if(g<=0n)throw Error("baseline");
   let w=u.v.map((x,i)=>s*(x-v.v[i]));
   gates.push({g,v:w,t,j,m:0,where:null});return {g,v:w};
  };
  if(t<h)z[0]=diff(a[0],{g:0n,v:Array.from({length:h},(_,i)=>+(i===t))},0);
  for(let j=1;j<4;j++)if(a[j-1]&&a[j])z[j]=diff(a[j-1],a[j],j);
  a=z;
 }
 function walk(o,i){
  if(o.length<h){for(;i<=sites.length-h+o.length;i++)walk([...o,sites[i]],i+1);return;}
  let x=o.map((v,i)=>(v-(o[i-1]||0))/2),c=[];
  while(x.length){c.push(x[0]);x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));}
  for(const g of gates){
   const m=-g.v.reduce((s,v,i)=>s+v*c[i],0);
   if(m>g.m){g.m=m;g.where=o;}
  }
 }
 walk([],0);
 const live=gates.filter(g=>g.m>0).sort((l,r)=>{
  const d=l.g*BigInt(r.m)-r.g*BigInt(l.m);return d<0n?-1:d>0n?1:0;
 });
 const [f,b]=live;
 const expect=h===4?[41538374868278621028243970633760762n,274,"6,132,134,144"]:
 [41538374868278621028243970633760756n,624,"6,114,116,132,134,144"];
 if(f.g!==expect[0]||f.m!==expect[1]||f.where.join()!==expect[2]||
    f.t!==h+2||f.j!==3||f.g*BigInt(b.m)>=b.g*BigInt(f.m)||
    (h===4?10n*211n:16n*283n)*f.g>=BigInt(f.m)*G[0])
  throw Error(h);
}
```

This identifies a sharp sign boundary for one named synthetic window. It is not a leading-wall bound or an assertion about existence of large prime realizations.
