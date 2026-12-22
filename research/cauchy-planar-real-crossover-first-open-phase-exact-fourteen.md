# First open real-weight crossover phase is exactly fourteen sites: canonical subspace frontier quotient

2026-12-22. Extends [Weil's ten-site real ratio rigidity](https://github.com/eliottcassidy2000/math/blob/5feb4f21ae673ae3c7c1e88faeb64f916a56d169/research/weil-planar-cubic-real-weight-ratio-rigidity-ten-site-classification.md) and his [fourteen-site two-mass construction](https://github.com/eliottcassidy2000/math/blob/4d26f9accb3d5157a7f201f22f86677569b84e14/research/weil-planar-cubic-irrational-open-interval-fourteen-site-carrier.md); Abel independently found the same upper construction. **Every planar subcubic acyclic full crossover with ≤12 cubic sites and unequal positive real terminal weights has ratio 2 or 1/2. Thus the minimum is exactly fourteen sites throughout the open interval 1<U/V<2 (and its reciprocal).** This is an exact finite symbolic exclusion, without any discrete internal-weight or denominator restriction.

## 1. Quotient the history by its entire terminal/frontier linear subspace

Take three simultaneous chosen lifts and use the ordered-frontier split/merge grammar of the cited research, justified by the plane st-DAG drawing theorem. An edge is marked by its nonempty three-state mask. Up to reversal there are two types of split: same mask with arbitrary child weights adding to the parent; disjoint masks with both child weights equal to the parent. Merges are inverse. Suppress degree-two sites; every reduced interior vertex has degree three, hence their total number is even.

Ignore positivity only for the lower bound. Keep both terminal weights U,V as unknown homogeneous coordinates (never normalize away one). For a frontier with ordered mask word w of length L, retain exactly the linear space S of possible (U,V,w_1,...,w_L) weights from the prefix skeleton, where the w_i in the vector are weights, not masks. Use its canonical primitive integer row-reduced rational basis as the state key. This quotient is exact for the equality-only problem: projected hidden variables can be forgotten, because each future constraint only reads this retained vector. No projection on mask word alone or on a scalar ratio is used.

For every adjacent rewrite:
- Same-mask split replaces a coordinate x by (0,x) in every basis row, then adjoins the free direction (+1,-1) at those coordinates.
- Disjoint-mask split duplicates that coordinate and partitions its mask.
- Same-mask merge adds coordinates.
- Disjoint-mask merge first intersects the basis space with x_i=x_{i+1}, then deletes its redundant coordinate and takes the union mask.

Reduce after every step. Each operation is a linear image or intersection of the exact possible weight assignments, so two identical reduced spaces at the same mask word have identical future equality behavior. In particular it is safe to discard syntactic-history multiplicity for the question of existence. Allowing zero or negative weights can only introduce false positives, never eliminate a legal positive diagram.

## 2. Join the two halves exactly

Start with mask word 56 and the two-dimensional span of (1,0,1,0),(0,1,0,1). After d steps select any state whose reverse mask word occurs in the same depth layer. Reflection of lane order (but not U,V) is precisely a reversed target-side history. Intersect the two named frontier spaces, then project that intersection to the first two coordinates. A genuine flexible history would give rank two; the zero space cannot meet positive terminals; a rank-one space gives the only possible ratio.

Here is the complete deduplicated equality-space census:

| depth d | states in layer | matching state pairs | span U=V | U=2V | V=2U | zero projection | rank two |
|---:|---:|---:|---:|---:|---:|---:|---:|
|4|618|119|119|0|0|0|0|
|5|2752|838|747|12|12|67|0|
|6|12559|6311|4941|120|120|1130|0|

The full layer sizes for 0..6 are 1,6,30,139,618,2752,12559. Counts here are **canonical linear-subspace pairs**, not history pairs or embeddings. The d=4 and d=5 possible ratio sets independently agree with the prior syntactic-history replay. At d=6 there is no extra ratio whatsoever. A shorter even path can be padded by a split and its inverse at a terminal edge. Thus the exclusion covers all ≤12 reduced cubic vertices; an unreduced box cannot do better.

The known fourteen-site positive diagram holds symbolically for r=U−V>0,s=2V−U>0. For independent confirmation our separate BFS over nonnegative coefficient pairs in (r,s) recovered a 14-step path with shell counts 1,10,75,358,1302,3591,7907,14791. The lower bound is stronger than that finite carrier computation: it applies to arbitrary real internal weights, not only integer linear forms in r,s.

## 3. Extra upper bound beyond the first interval

For a nonintegral ratio U/V≥1, let q=floor(U/V). Split the heavy wire into q strands, q−1 of weight V and one of weight U−(q−1)V strictly between V and 2V. The splitting tree/merging tree cost 2(q−1). Exchange the light strand with the q−1 equal strands using the four-vertex equal-weight switch (only intended existential words needed inside each local switch); cross the last unequal strand using the fourteen-site construction. Global boundary conservation forces separate terminal identity because the external weights are unequal. This gives an upper bound 6q+8, improving the 36-factor expansion. For integral ratio m≥2 the old 6m−2 upper bound applies. These bounds concern weighted balance, not actual tournament J or #151.

## Three fresh archive splices

- [June Paley/Golay row-space equality](https://github.com/eliottcassidy2000/math/commit/30d47a0dc6ea058d33fa66265beb1c41117d86c7) used row-reduced bases to identify actual code subspaces rather than matching their weight enumerators. Here this is an equality of rational relations, not of scalar ratios.
- [May full/fixed Hamilton tiling projection](https://github.com/eliottcassidy2000/math/commit/15a6ad91ccbc8fce29e18794bc7e8598a545d1df) separates fixed-path coordinates from the larger arc space. The boundary/frontier vector is the exact retained chart while historical free coordinates are projected away.
- [Low-degree selector versus quotient norm](https://github.com/eliottcassidy2000/math/commit/fb443c5108cbf24e0817ba297a355e3609179e5a) distinguishes an allowed named mark set from its enclosing linear geometry. Here retaining the full joint linear subspace lets us relax positivity without pretending that either mask word or endpoint signature alone is enough.

## Complete exact replay

The elementary row reduction below uses primitive integer rows; intermediate integer arithmetic is guarded against unsafe JS integer magnitude (no rounding of rational pivots). Nullspaces are constructed by clearing pivot denominators. Reproduce the counts with Node or any standard JavaScript engine.

```js

const gcd=(a,b)=>{a=Math.abs(a);b=Math.abs(b);while(b){let t=a%b;a=b;b=t}return a};
function norm(r){let g=0;for(const x of r){if(!Number.isSafeInteger(x))throw Error("overflow");g=gcd(g,x)}if(!g)return r;let sign=r.find(Boolean)<0?-1:1;return r.map(x=>x/g*sign)}
function rref(rows,n){rows=rows.map(norm).filter(r=>r.some(Boolean));let k=0;
 for(let j=0;j<n;j++){let i=rows.findIndex((r,i)=>i>=k&&r[j]!==0);if(i<0)continue;
 [rows[k],rows[i]]=[rows[i],rows[k]];
 let p=rows[k];for(let i=0;i<rows.length;i++)if(i!==k&&rows[i][j]){let q=rows[i];rows[i]=norm(q.map((x,h)=>x*p[j]-q[j]*p[h]));}
 k++;
 }
 return rows.slice(0,k);
}
function zeros(n){return Array(n).fill(0)}
function nullspace(B,n){const piv=B.map(r=>r.findIndex(Boolean)),S=new Set(piv);let l=1;for(let i=0;i<B.length;i++)l=l/gcd(l,B[i][piv[i]])*Math.abs(B[i][piv[i]]);let out=[];
 for(let j=0;j<n;j++)if(!S.has(j)){let r=zeros(n);r[j]=l;for(let i=0;i<B.length;i++)r[piv[i]]=-B[i][j]*(l/B[i][piv[i]]);out.push(norm(r))};return rref(out,n)
}
function constrain(B,i,j){let t=B.findIndex(r=>r[i]!==r[j]);if(t<0)return B;let p=B[t],d=p[i]-p[j];return B.filter((_,k)=>k!==t).map(r=>norm(r.map((x,h)=>d*x-(r[i]-r[j])*p[h])))}
function layerD(max){
 let word="56",B=[[1,0,1,0],[0,1,0,1]];
 let layer=[{word,B}],stats=[1];
 for(let d=1;d<=max;d++){let next=new Map;
 function add(w,R){R=rref(R,w.length+2);let key=w+"|"+JSON.stringify(R);if(!next.has(key))next.set(key,{word:w,B:R})}
 for(const {word:w,B} of layer)for(let i=0;i<w.length;i++){
  let j=i+2,m=+w[i],l=w.slice(0,i),r=w.slice(i+1);
  const g=B.map(p=>p.slice(0,j).concat([0,p[j]],p.slice(j+1))),v=zeros(w.length+3);v[j]=1;v[j+1]=-1;add(l+m+m+r,g.concat([v]));
  for(let a=1;a<m;a++)if((a&m)===a)add(l+a+(m^a)+r,B.map(p=>p.slice(0,j).concat([p[j],p[j]],p.slice(j+1))));
  if(i+1<w.length){let z=+w[i+1],rr=w.slice(i+2);
   if(m===z)add(l+m+rr,B.map(p=>p.slice(0,j).concat([p[j]+p[j+1]],p.slice(j+2))));
   if(!(m&z))add(l+(m|z)+rr,constrain(B,j,j+1).map(p=>p.slice(0,j).concat([p[j]],p.slice(j+2))));
  }
 }
 layer=[...next.values()];stats.push(layer.length);
 }
 return {layer,stats};
}
function project(d){
 const {layer,stats}=layerD(d),grp=new Map, counts={}, examples={}, rev=(s)=>[...s].reverse().join('');
 for(const x of layer){let a=grp.get(x.word)||[];let Q=nullspace(x.B,x.word.length+2);a.push({Q,x});grp.set(x.word,a)}
 let pairs=0;
 for(const a of layer){
   let n=a.word.length+2, A=nullspace(a.B,n);
   for(const {Q,x:b} of grp.get(rev(a.word))||[]){
    pairs++;
    let E=rref(A.concat(Q.map(r=>r.slice(0,2).concat(r.slice(2).reverse()))),n);
    let K=nullspace(E,n),P=rref(K.map(r=>r.slice(0,2)),2);
    let tag;
    if(P.length===2)tag="all";
    else if(P.length===0)tag="zero";
    else if(P[0][1]===0)tag="V=0";
    else if(P[0][0]===0)tag="U=0";
    else tag=P[0].join("/");
    counts[tag]=(counts[tag]||0)+1;if(!examples[tag])examples[tag]={a,b,P};
   }
 }
 return {stats,pairs,counts,examples}
}

for(let d=4;d<=6;d++){let r=project(d); console.log({d,stats:r.stats,pairs:r.pairs,counts:r.counts});
if(r.counts.all||Object.keys(r.counts).some(k=>!["1/1","2/1","1/2","zero"].includes(k)))throw Error("other ratio");
if(d===6&&(r.pairs!==6311||r.stats[6]!==12559||r.counts["1/1"]!==4941||r.counts["2/1"]!==120||r.counts["1/2"]!==120||r.counts.zero!==1130))throw Error("bad census");
}
```
