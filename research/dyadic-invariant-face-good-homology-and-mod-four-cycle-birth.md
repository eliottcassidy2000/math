# A quaternion tetrahedron defect becomes a cycle at precision four

This continues the [mod-two invariant boundary comparison](https://github.com/eliottcassidy2000/math/blob/2f9c209c84781d2cf09e76f81114fe0e4b47cc12/research/weil-dyadic-exterior-face-boundary-nonlifting-orbit-homology.md) and the [marked signed Hurwitz block](https://github.com/eliottcassidy2000/math/blob/214221cc68e185ba13b3ad08e4a82f87095124ad/research/nemenyi-hurwitz-signed-permutation-dyadic-nonlifting-census.md). The object is the invariant full augmented simplex on the eight regular names, not the selected Latin sheet. Degrees below count face cardinality.

Let I be the complex of integral invariant chains, and M_a the mod 2^a invariant chains. The quotient B of M_a by I/2^aI consists of bad orbit bits, supported in even degree. There are two distinct questions: whether a bad bit survives the boundary *at this precision*, and whether that bit lifts to the next precision. Reduction kills every bad quotient bit regardless of the first answer.

If V_k is the binary boundary matrix from a bad orbit to the preceding signed good basis (take the unsigned top digit), then the connecting map sends v to the cycle represented by 2^(a−1)V_k v in I/2^aI. Its rank is the dimension of that span modulo im d_k of the good complex. Put the good d_k in 2-primary Smith form with the same left operations applied to V_k. A pivot 2^r absorbs the top digit iff r<a. A zero row never absorbs it. In particular one may compute **all** precisions at once: retain rows in the transformed V_k corresponding to zero pivots or valuations r≥a, and take their rank mod two.

## Exact outcome

| Group | Rank of δ at k=2,4,6 mod 2 | Rank at k=2,4,6 mod 4 and every higher precision |
| --- | --- | --- |
| D8 | 1,0,3 | 1,0,3 |
| Q8 | 1,3,1 | 1,2,1 |

The quaternion tetrahedron quotient therefore has **no** cycle bit mod 2 but **one** cycle bit at every precision starting mod 4. It still never lifts as a nonzero bad quotient bit. The dihedral tetrahedron quotient has one cycle bit at every precision. Counting the possible top-digit labels, cycle-survival at a given precision, and compatible liftability are three different tests.

The good integral homology is also explicit. For D8 the only nonzero groups are H0=Z/8 and H4=(Z/2)^2⊕Z/4. For Q8 they are H0=Z/8, H2=(Z/2)^2, H3=Z/2, H4=Z/2 and H5=(Z/2)^2. Indeed the invariant operator wedging with the sum of all eight vertex vectors is a contraction up to the scalar 8. Therefore all integral good-frame homology is killed by 8; it has no free part or odd torsion. The torsion of the cokernel of d_(k+1) is exactly H_k(I), because the quotient by the cycle kernel embeds in a free chain group. The good d4 for Q8 has three unit pivots and one 2-pivot; the latter absorbs one top bit at precision four that it could not absorb mod two. The two remaining directions of the obstruction are carried by the zero-pivot rows. This explains the jump, rather than extrapolating a finite table.

## Exact replay

Orbit stabilizer signs are computed before taking the binary connecting matrix. Modular Smith elimination multiplies each least-valuation pivot by an odd inverse and eliminates below it by a row operation; its remaining row entries are then cleared by column operations, which leave the transformed top-digit columns alone. The observed good ranks are the rational ranks (checked by the contracting argument); all their nonzero valuations are at most three. Thus the displayed stable ranks are exact.
```js
const pop=x=>{let s=0;for(;x;x&=x-1)s++;return s};
function boundary(quaternion){
 const K=Array.from({length:9},()=>[]),seen=new Set();
 const mul=(a,b)=>((a%4+(a<4?b%4:-(b%4))+(quaternion&&a>=4&&b>=4?2:0)+8)%4)+4*((a>>2)^(b>>2));
 for(let x=0;x<256;x++){if(seen.has(x))continue;const O=new Map();let bad=false;
 for(let a=0;a<8;a++){let t=0,s=1,prev=[];for(let b=0;b<8;b++)if(x>>b&1){const j=mul(a,b);t|=1<<j;for(const i of prev)if(i>j)s=-s;prev.push(j);}
 if(O.has(t)&&O.get(t)!==s)bad=true;O.set(t,s);seen.add(t);}
 K[pop(x)].push({x,O,bad});
 }
 const G=K.map(row=>row.filter(x=>!x.bad)),B=K.map(row=>row.filter(x=>x.bad));
 function entry(y,O,unsigned){
  let s=0;for(const [x,sign] of O)if((x&y)===y) s+=unsigned?1:sign*(-1)**pop(x&((x^y)-1));
  return s;
 }
 return Array.from({length:8},(_,h)=>[G[h].map(({x})=>G[h+1].map(({O})=>entry(x,O,false))),G[h].map(({x})=>B[h+1].map(({O})=>entry(x,O,true)%2))]);
}
function piv(A,V,a){
 let q=2**a;
 const md=x=>(x%q+q)%q, C=A.map(r=>r.map(md)), W=V.map(r=>r.map(x=>x*q/2)),m=C.length,n=C[0]?.length??0;
 let r=0,vals=[];
 while(r<m&&r<n){let i0=-1,j0=-1,d=q;
  for(let i=r;i<m;i++)for(let j=r;j<n;j++)if(C[i][j]){const v=C[i][j]&-C[i][j];if(v<d){i0=i;j0=j;d=v;}}
  if(i0<0)break;
  [C[r],C[i0]]=[C[i0],C[r]];[W[r],W[i0]]=[W[i0],W[r]];
  for(const row of C)[row[r],row[j0]]=[row[j0],row[r]];
  let c=C[r][r]/d,u=1;while(md(c*u)!==1)u+=2;
  C[r]=C[r].map(x=>md(u*x));W[r]=W[r].map(x=>md(u*x));
  for(let i=r+1;i<m;i++){const c=C[i][r]/d;C[i]=C[i].map((x,j)=>md(x-c*C[r][j]));W[i]=W[i].map((x,j)=>md(x-c*W[r][j]));}
  vals.push(Math.log2(d));r++;
 }
 const span=[];
 for(const row of W.slice(r)){let w=row.reduce((x,v,j)=>x|(+(v!==0)<<j),0);while(w){const k=31-Math.clz32(w);if(!span[k]){span[k]=w;break;}w^=span[k];}}
 return {vals,Delta:span.filter(Boolean).length};
}
function replay(){
 return [false,true].map(Q=>{const M=boundary(Q),h=M.map(([m,v])=>piv(m,v,7).vals.filter(Boolean)),delta=[1,2,3,4,5].map(a=>[2,4,6].map(k=>piv(...M[k-1],a).Delta));return {h,delta};});
}
console.log(JSON.stringify(replay()));
```

Archive comparisons: [cycle kernel versus a single named read](https://github.com/eliottcassidy2000/abstract-structures/blob/47ba3fd432257bae29218af65c215d858dd03eb1/concepts/exact-vs-noisy-traces/named-cycle-kernel-versus-erasure-of-one-read.md); [crossed-face dyadic read budgets](https://github.com/eliottcassidy2000/math/blob/c0c2700c53dc4ff719f3dc5bf40823db28141d24/research/latin-16-crossed-face-dyadic-central-linear-read-budget.md). This is a boundary and precision comparison, not a construction of an isothermal pressure field or an absolute shtuka.
