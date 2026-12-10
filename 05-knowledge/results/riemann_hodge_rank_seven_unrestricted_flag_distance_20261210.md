# Exact unrestricted rank-seven distance: 1,344 flags

2026-12-10. On the rank-seven four-plane flag space, two **distinct two-dimensional exterior obstruction codes** have minimum support distance **1,344**. For pairs of codes intersecting trivially the sharp distance is **1,536**. These are distances of the exterior profiles, not assertions that every one of these flags has a surface realization.

Use volume duality to work in \(\Lambda^3\mathbb F_2^7\), evaluated on the 11,811 dual three-planes. Put \(w(x)\) for a scalar weight and \(s(U)\) for the union support of a code. The [Kaipa–Pillai spectrum](https://arxiv.org/abs/1203.0290) has minimum 4,096 attained exactly by the simple words, next weight 5,120, and maximum 6,016. A sum of two distinct simple words weighs at most 5,504: meeting in dimensions two, one or zero gives respectively 4,096, 5,120 or 5,504. In the last case the disjoint decomposition is unique, as in the [rank-seven split argument](https://github.com/eliottcassidy2000/math/commit/a54936b78d6389b736222ac95783054ecbff303c). Explicitly inside the six-dimensional support of a disjoint sum, the covectors with zero or simple contraction are the union of the two annihilators of the original triples; their maximal linear pieces recover the two summands.

## Disjoint codes: a 3-by-3 simple-word board

Let \(U\cap V=0\), both of dimension two. Their six nonzero pure words are supplemented in \(U+V\) by nine mixed words \(u+v\), one per cell in a \(3\times3\) board. Each coordinate in the support of an \(e\)-space is read by \(2^{e-1}\) of its nonzero words. Consequently
\[
\begin{aligned}
 |\operatorname{supp}(U)\triangle\operatorname{supp}(V)|
 &=2s(U+V)-s(U)-s(V)\\
 &=\tfrac14\left(\sum_{\rm mixed}w-\sum_{\rm pure}w\right).
\end{aligned}
\]

Mark exactly the simple mixed words. If a pure word is the sum of two marked cells in a common row or column, it has weight at most 5,504. If it has **two** such representations, it has weight at most 5,120 by uniqueness of the disjoint split. Otherwise use 6,016. On the mixed side each marked word costs 4,096 and each unmarked word costs at least 5,120. The constraints needed here are entirely on the board: for a fixed pure word, count marked pairs in the complementary two rows or columns. Enumerating the 512 binary boards gives these bounds; no assumption that a board is geometrically realizable is needed.

| Nonsimple mixed words | Distance lower bound from the board |
|---:|---:|
| 0 | 1,536 |
| 1 | 1,792 |
| 2 | 1,856 |
| 3 | 1,728 |
| 4 | 1,664 |
| 5 | 1,728 |
| 6 | 1,728 |
| 7 | 1,984 |
| 8 | 2,240 |
| 9 | 2,496 |

Equality thus requires **all nine mixed words simple** and every pure word of weight 5,120. This occurs in the Klein chart. On bivectors of a four-space take the Pfaffian in coordinates \((12,13,14,23,24,34)\); choose the two planes of bivectors generated respectively by bitmasks \((12,22)\) and \((14,18)\), with low bit corresponding to coordinate 12. They are two orthogonal anisotropic planes for the Pfaffian (each has all three nonzero values one). Therefore all mixed words have Pfaffian zero and are simple, while all six pure words have rank four. Extend the bivectors to a five-space and volume-dualize there to trivectors, then include into the seven-space. The simple and nonsimple ranks become weights 4,096 and 5,120 respectively; the direct replay below verifies them and the resulting distance on the 11,811 actual planes.

## Intersecting codes: the global minimum

If \(U=\langle a,b\rangle\) and \(V=\langle a,c\rangle\), the symmetric difference is where \(a=0\), \(b+c=1\), so its size is
\[
                   \tfrac12\bigl(w(b+c)+w(a+b+c)-w(a)\bigr).
\]
If one of the first two words is nonsimple this is at least \((4096+5120-6016)/2=1600\). If both are simple, their sum \(a\) weighs at most 5,504, giving 1,344. To attain it take \(p=e_{123}\), \(q=e_{456}\), \(a=p+q\), \(b=e_{127}\), and \(c=b+p\). The disjoint-code bound is strictly larger, so the unrestricted profiles allow unique recovery from up to **671 arbitrary flips** or **1,343 known erasures** within this two-direction model.

## Exact replay

First enumerate the 512 boards with the uniqueness cap. Then verify witnesses of both distances by direct evaluation on every dual three-plane.

```js
const mins=Array.from({length:10},()=>1e9),examples=[];
for(let x=0;x<512;x++){
 const T=Array.from({length:9},(_,k)=>(x>>k)&1);
 const C=Array(6).fill(0);
 for(let i=0;i<3;i++)for(let j=0;j<3;j++)for(let k=j+1;k<3;k++){
  C[3-j-k]+=T[3*i+j]*T[3*i+k];C[6-j-k]+=T[3*j+i]*T[3*k+i];
 }
 const b=9-T.reduce((x,y)=>x+y,0);
 const cap=C.reduce((n,m)=>n+(m===0?6016:m===1?5504:5120),0);
 const d=(4096*(9-b)+5120*b-cap)/4;
 if(d<mins[b]){mins[b]=d;examples[b]=[x,C];}
}
console.log(mins,examples);
const basis=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)basis.push([i,j,k]);
function tri(a,b,c){
 let x=0n;
 for(let t=0;t<basis.length;t++){
  const [i,j,k]=basis[t];
  const A=(a>>i)&1,B=(a>>j)&1,C=(a>>k)&1,D=(b>>i)&1,E=(b>>j)&1,F=(b>>k)&1,G=(c>>i)&1,H=(c>>j)&1,I=(c>>k)&1;
  if((A*(E*I+F*H)+B*(D*I+F*G)+C*(D*H+E*G))&1)x|=1n<<BigInt(t);
 }return x;
}
const all=new Set;for(let a=1;a<128;a++)for(let b=a+1;b<128;b++)for(let c=b+1;c<128;c++)
 if(c!==(a^b))all.add(tri(a,b,c));
if(all.size!==11811)throw Error(all.size);
const t=(i,j,k)=>tri(1<<i,1<<j,1<<k);
const dual=x=>{
 const pairs=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 return pairs.reduce((v,p,k)=>v^((x>>k)&1?t(...[0,1,2,3,4].filter(i=>!p.includes(i))):0n),0n);
};
const parity=x=>{let z=0;while(x){z^=1;x&=x-1n;}return z;};
const hit=(f,g,p)=>parity(f&p)|parity(g&p);
const [u,v,w,z]=[12,22,14,18].map(dual),a=t(0,1,2),b=t(3,4,5),d=t(0,1,6);
function dist(u,v,w,z){let n=0;for(const p of all)n+=hit(u,v,p)^hit(w,z,p);return n;}
const D=dist(u,v,w,z),I=dist(a^b,d,a^b,d^a);
if(D!==1536||I!==1344||Math.min(...mins)!==1536)throw Error([D,I,mins]);
console.log({distinctEvaluatingPlanes:all.size,disjointWitness:D,intersectingWitness:I});

```
