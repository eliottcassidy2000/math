# Three small pencil reads determine the eight-spoke volume bit

Let V = F₂⁸, E(a)=Exp(a) be the divided-power exterior word of a bivector, and set

    P(a,b) = (1+E(a))(1+E(b)) = Y + Z + ε·vol,

where Y and Z have degrees four and six. The new statement is stronger than a nonexistence check: **the volume bit ε is determined by three basis-invariant integer reads**, for every alternating pencil (a,b), even when neither generator is nondegenerate. It does not require recovering either bivector, or even the whole sextic Z.

1. R = rank of the wedge map Λ²V → Λ⁶V, X ↦ X∧Y.
2. S = rank of the alternating two-form dual to Z under the unique nonzero binary volume form.
3. H = number of unordered distinct nonzero vector pairs v,w for which contraction of the dual four-form of Y by v and w has rank exactly two.

The first two reads leave only the following three ambiguous signatures. In each row the third read separates the outcomes exactly.

| (R,S) | H when ε=0 | H when ε=1 |
|---|---:|---:|
| (20,4) | 2664 | 735 |
| (22,6) | 2676 | 2166 |
| (26,8) | 1575 | 765 |

All other occurring signatures with ε=1 are (14,6), (18,0), (18,6), (18,8), (20,8), and (26,4). All remaining signatures have ε=0. These counts are on labeled vector pairs; equivalently divide H by three to count binary two-planes, since each such plane has three unordered distinct nonzero pairs with the same contracted two-form.

## A 136-pencil proof

We use [Scharlau's alternating-pencil congruence classification](https://doi.org/10.1007/BF01214270); see also the [explicit Kronecker block discussion](https://dml.cz/dmlcz/132949). Bivectors are alternating forms on the dual space, so the classification applies unchanged. For clarity the blocks used in the enumeration are:

* Odd singular block of size 2j+1: use j row sites and j+1 column sites; the cross blocks for a,b are consecutive identity inclusions with shifts 0 and 1. Include j=0, the one-dimensional common radical.
* Finite regular block of size 2s: the two cross blocks are I_s and the companion matrix of a monic irreducible primary power p^l of degree s.
* Infinite regular block of size 2s: exchange the cross blocks I_s and the nilpotent size-s companion matrix.

Take orthogonal direct sums of any multiset totaling eight sites. Over F₂ the regular primary irreducibles of relevant degree ≤4, as coefficient masks, are 2,3,7,11,13,19,25,31. These give 136 representatives. For each block sum, compute P from E(a)+E(b)+E(a+b)+1 using the principal Pfaffian recursion. There are 20 coarse signatures (R,S). Record H only for signatures with both possible top bits, then verify the table. No unrecorded matrices or optimization solver are needed.

Every read is unchanged by a binary change of basis, since the unique nonzero volume is fixed by every invertible matrix over F₂. Simultaneous congruence therefore transfers the finite separation to arbitrary pencils. This also proves the certificate when an individual generator, or every nonzero member of the pencil, is singular. The use of the pencil classification is independent of [Hadamard's six-chart obstruction](https://github.com/eliottcassidy2000/math/commit/3027808b6915715fa7acb5e7948f1b3e2a4d8d86), which normalizes one full-rank generator and enumerates a linear kernel.

## Application: a smaller set of necessary equalities for six charts

For six charts whose constant and degree-two sums vanish, partition the six bivectors into two triples. Their sums agree, so translating by that common sum makes each triple sum zero. Its three exterior words sum to 1+P for some pencil, including the degenerate cases. The six-chart sum in these translated coordinates is therefore P(a,b)+P(c,d). If the quartics agree and the two sextics even **have the same dual rank**, the table forces the two volume bits to agree. Thus one need not test equality of all 28 sextic coefficients to rule out a pure eight-volume.

Translation multiplies the exterior result by an exponential, so it fixes a pure top read. Together with the four-chart obstruction and [Shannon's eight-chart construction](https://github.com/eliottcassidy2000/math/commit/3ce49528f4f65d60768fd43bdfe934c232c4b0f8), this gives a second certificate of the exact eight-chart top-read minimum. It does not settle the shared short-prefix minimum.

## Replay (Node.js)

```js

const n=8, P=Array.from({length:256},(_,x)=>x.toString(2).replace(/0/g,"").length);
const bit=x=>31-Math.clz32(x);
const B=Array.from({length:9},(_,d)=>P.map((p,i)=>p===d?i:-1).filter(i=>i>=0));
function pf(M){const f=new Uint8Array(256);f[0]=1;for(let x=1;x<256;x++)if(!(P[x]%2)){
 let a=x&-x,i=bit(a),y=x^a;
 for(let l=y&M[i];l;l&=l-1)f[x]^=f[y^(l&-l)];
 }return f;
}
function comp(poly,l){let p=1;for(let i=0;i<l;i++){let z=0;for(let j=0;poly>>j;j++)if(poly>>j&1)z^=p<<j;p=z;}return p;}
const blocks=[];
for(let k=0;k<=3;k++){const a=[],b=[];for(let i=0;i<k;i++){a.push([i,k+i]);b.push([i,k+i+1]);}blocks.push([2*k+1,a,b,"K"+k]);}
for(const x of [0,2,3,7,11,13,19,25,31]){
 const deg=x?bit(x):1;
 for(let l=1;deg*l<=4;l++){
  const p=comp(x||2,l),m=deg*l,I=[],C=[];
  for(let i=0;i<m;i++){
   I.push([i,m+i]);const v=i===m-1?p^(1<<m):1<<(i+1);
   for(let j=0;j<m;j++)if(v>>j&1)C.push([j,m+i]);
  }blocks.push([2*m,x?I:C,x?C:I,x+'^'+l]);
 }
}
const cat=[];
function go(j,r,A,V,name){
 if(r===8){const W=A.map((x,i)=>x^V[i]),p=pf(A),q=pf(V),s=pf(W),g=p.map((v,i)=>v^q[i]^s[i]^Number(i===0));
 cat.push({name:name.join(','),g,A,V});return;}
 for(let i=j;i<blocks.length;i++){
  const [m,a,b,lab]=blocks[i];if(r+m>8)continue;
  function add(M,E){const T=M.slice();for(const [x,y] of E){T[x+r]|=1<<(y+r);T[y+r]|=1<<(x+r);}return T;}
  go(i,r+m,add(A,a),add(V,b),[...name,lab]);
 }
}go(0,0,Array(8).fill(0),Array(8).fill(0),[]);
function rk(rows){const C=new Map();for(let x of rows){while(x&&C.has(x.toString(2).length))x^=C.get(x.toString(2).length);if(x)C.set(x.toString(2).length,x);}return C.size;}
const vec=A=>A.reduce((r,j)=>r|(1n<<BigInt(j)),0n);
function wedgeRanks(g,j,t){
 const S=B[4].filter(x=>g[x]),T=B[6].filter(x=>g[x]);
 const A=B[j].map(u=>vec(S.filter(v=>!(u&v)).map(v=>u|v))),Z=B[j].map(u=>vec(T.filter(v=>!(u&v)).map(v=>u|v)));
 return [rk(A),rk(Z),rk(A.map((a,i)=>a|(Z[i]<<256n)))];
}
function sig0(g){return [B[4].every(x=>!g[x]),B[6].every(x=>!g[x]),...([1,2,3,4].flatMap(j=>wedgeRanks(g,j)))].join();}
function collisions(key){
 const m=new Map();for(const a of cat){const k=key(a.g);if(!m.has(k))m.set(k,[[],[]]);m.get(k)[a.g[255]].push(a.name);}
 return [...m].filter(([k,c])=>c.every(d=>d.length));
}

function dual(g,d){let f=new Uint8Array(256);for(const x of B[d])f[x]=g[x^255];return f;}
function contract(g,x,d){const q=new Uint8Array(256);for(const m of B[d-1]){
 let s=0;for(let u=x&~m;u;u&=u-1)s^=g[m|(u&-u)];q[m]=s;}return q;}
function rank2(y){const S=B[1].map(j=>B[1].reduce((a,i)=>a|((i!==j?y[i|j]:0)?i:0),0));
 const p=[];let r=0;for(let x of S){while(x&&p[bit(x)])x^=p[bit(x)];if(x){p[bit(x)]=x;r++;}}return r;}

function keys(g){
 const y=dual(g,4), z=dual(g,2), S=B[4].filter(i=>g[i]);
 const r=rk(B[2].map(u=>vec(S.filter(v=>!(u&v)).map(v=>u|v))));
 return [r,rank2(z)].join(',');
}
function twoRankPairs(g){
 const y=dual(g,4);let n=0;
 for(let v=1;v<256;v++){
  const c=contract(y,v,4);
  for(let w=v+1;w<256;w++)if(rank2(contract(c,w,3))===2)n++;
 }
 return n;
}
const tab=new Map;
for(const a of cat){
 const k=keys(a.g);if(!tab.has(k))tab.set(k,[[],[]]);tab.get(k)[a.g[255]].push(a);
}
const summary={};for(const [k,z] of tab)if(z[0].length&&z[1].length){
 const t=z.map(L=>[...new Set(L.map(a=>twoRankPairs(a.g)))].sort((a,b)=>a-b));
 if(t[0].some(x=>t[1].includes(x)))throw Error(k);
 summary[k]=t;
}
if(cat.length!==136 || tab.size!==20 || JSON.stringify(summary)!=='{"20,4":[[2664],[735]],"22,6":[[2676],[2166]],"26,8":[[1575],[765]]}')throw Error(JSON.stringify({n:cat.length,sz:tab.size,summary}));
console.log({catalogue:cat.length, coarse:tab.size, summary});

```
