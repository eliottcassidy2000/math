# The 30-wrap absolute bank needs 33 cells for three wrong reports

Hold fixed the ten concrete orders of [the 24-cell two-error optimum](https://github.com/eliottcassidy2000/math/blob/5f85176a8e0f5cccbaa214a51edbf21fa05f35ee/research/heraclitus_collatz_thirty_wrap_absolute_two_fault_global_optimum_20261216.md), and the same absolute parity-incidence observation: a physical product with mask A returns its dot product with an arbitrary ten-bit input. This is not the raw single-hidden-order question.

* Distance seven takes **exactly 33 physical products**, all in the common square of radius 22,389. This corrects three wrong reports.
* Distance eight takes **exactly 37** in radius 22,445. This corrects three errors and an erasure.
* The same exact lower tariff realizes distance 8k and 8k+7 through distance 64 on this concrete board. For instance, distance 15 (seven errors) takes 70 cells in radius 23,417. The construction chooses fresh products in every copy; it does not reread any faultable address.

## Exact proof

The cited integer dual attaches total weight 37 to input differences, and a single available mask meets weight at most 8, even in the relaxation where every integer product is readable. Repeating a mask does not evade the bound. Therefore any distance-d bank costs at least ceil(37d/8). For d=7,8 those bounds are 33,37, and for d=8k or 8k+7 they add exactly. The tables of nonnegative multiplicities below attain 33 and 37; each code distance is checked on all 1,023 nonzero differences. Adding mask multisets adds their distance guarantees. For physical realization, enumerate the finite union of active strips at the actual ten orders, then use distinct products from each mask, ordered by their best square factorization. All examples below have the required number of products.

The square radius columns are verified upper bounds, not separately proved radius optima. One board order uses the [different merger phase already audited](https://github.com/eliottcassidy2000/math/blob/dd4ab3e63ea39166ae240a548145f38bb87ea2e6/research/collatz-petersen-integer-strip-reflection-common-aperture.md); here the orders are exactly the concrete board used for the earlier dual, not a claim about an all-297 family.

## Replay (Node.js)

```js
const m=[15277353,29165865,36110121,18749481,15908649,19696425,27271977,42423081,22221609,49998633];
const X=[1,2,3,4,5,8,9,10,16,18,32,36,48,64,72,80,96,128,144,208,256,257,258,260,386,512,520,530,584,768];
const U=[1,1,2,0,2,1,2,0,0,0,0,3,3,0,1,0,1,1,1,2,0,0,0,2,3,0,1,1,3,2]; // distance seven
const V=[1,1,2,0,3,1,2,0,0,0,0,4,3,0,1,1,1,1,1,2,0,0,0,1,4,0,1,1,3,3]; // distance eight
const L=[[783,2],[1,4],[8,2],[2,1],[256,3],[960,1],[383,1],[32,3],[4,3],
 [146,3],[64,2],[72,1],[128,4],[16,1],[36,1],[512,3],[520,1],[895,1]];
const par=x=>{x^=x>>8;x^=x>>4;x^=x>>2;x^=x>>1;return x&1};
const W=new Map();
for(const n of m)for(let j=1;j<=30;j++)for(let p=j*n;p<j*(n+12)&&p<31*m[0];p++){
 const a=m.reduce((s,z,i)=>s|((((p%z)^(p%(z+12)))&1)<<i),0);
 if(!W.has(a))W.set(a,new Set);W.get(a).add(p);
}
if(W.size!==30||X.some(a=>!W.has(a))||L.reduce((s,[z,w])=>s+w,0)!==37||
 [...W.keys()].some(a=>L.reduce((s,[z,w])=>s+w*par(z&a),0)>8))throw Error("dual");
const F=X.map(a=>[...W.get(a)].map(p=>{
 let x=Math.floor(Math.sqrt(p));while(p%x)x--;return [x,p/x];
}).sort((a,b)=>a[1]-b[1]||a[0]-b[0]));
const checks=[[7,22389],[8,22445],[15,23417],[16,23470],[23,23958],[24,23974],
 [31,25503],[32,26089],[39,27043],[40,27502],[47,39509],[48,39509],[55,65831],[56,65831],[63,89443],[64,89443]];
for(const [d,r] of checks){
 const c=X.map((z,i)=>(d%8?U[i]:0)+Math.floor(d/8)*V[i]);
 if(c.reduce((s,x)=>s+x)!==Math.ceil(37*d/8))throw Error("size");
 const P=new Set();
 for(let i=0;i<X.length;i++){
   if(F[i].length<c[i])throw Error("multiplicity");
   for(const [a,b] of F[i].slice(0,c[i])){
      let p=a*b;if(b>r||!W.get(X[i]).has(p)||P.has(p))throw Error("address");
      P.add(p);
   }
 }
 for(let z=1;z<1024;z++)if(X.reduce((s,a,i)=>s+c[i]*par(z&a),0)<d)throw Error("distance");
 console.log(d,P.size,r);
}
```

These are fixed-bank results on one board. They do not prove a universal minimum over other wrap caps, or claim indefinite repetition at one numerical product.
