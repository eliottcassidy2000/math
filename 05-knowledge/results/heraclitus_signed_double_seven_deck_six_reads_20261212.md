# Six motif counts capture every seven-deck change of a signed double

[Ramanujan's seven-vertex detector](https://github.com/eliottcassidy2000/math/commit/295fc0ab5db6798a581f09cf4799a1ff414d7dd6) shows that the complete seven-deck improves on the triangle count. Two refinements:

1. For any **fixed base** of order n>=5, changes of just six motif counts recover the entire change of the induced seven-deck, for any inside sign flip. The six canonical words (using Ramanujan's convention, upper triangle in binary) are **65537, 66081, 82593, 133122, 135174, 139302**.
2. Even the **whole four-deck of the switched base** does not determine this seven-deck. On five vertices start from transitive order 0<1<2<3<4 and reverse (0,4) and (1,3). Compare inside signs all positive versus flipping vertex 1. The two switched bases have the same four-deck (three copies of type 17 and one each of types 5 and 36). The doubles have six versus four copies of seven-type 204839.

The six reads are a basis of the local difference space exhibited below. This is not a claim that fewer reads fail on all actual sign pairs, or that the read identifies the inside sign word.

## Local factorization

Write C for the switched base. Swapping the two vertices of each negatively signed pair identifies the signed double with the double of C with all inside signs positive. Occupations with zero or one full pair are unchanged by sign variation on a fixed base: for one full pair, when its inside arc changes, swap that pair and simultaneously negate every chosen singleton label. Cross arcs are unchanged because they read the product of the two signs. At order seven the remaining cases are exactly two full pairs on five support vertices or three full pairs on four support vertices.

For a five-vertex base H let L(H) be the motif-count vector of its two-full-pair occupations. Let M(H) be the sum of the three-full-pair motif vectors of its four-vertex subbases. Both are ordinary isomorphism invariants. For each switching class of five-base tournaments choose an anchor H0, and let Z(H)=L(H)-L(H0) and T(H)=M(H)-M(H0). The exact finite certificate below establishes:

* The row rank of the concatenated matrix [Z,T] is six.
* The six stated coordinates of Z have row rank six.
* Those same coordinates of T are all zero.

A fixed five-vertex subset of the physical base keeps its switching class as the inside signs vary. Thus the differences of the two occupations sum to

    Delta deck_7 = sum_(five supports) Delta Z + (1/(n-4)) sum_(five supports) Delta T.

Each four-support occurs in n-4 five-supports, explaining the coefficient. The rank calculation says that all the Z and T coordinates on the right are linear functions of the six Z coordinates, since these already span the column space of [Z,T]. In the actual seven-deck the six coordinates coincide with the sums of the six Z changes because the corresponding T coordinates vanish. This proves the global statement for every n>=5 with one finite certificate. At n=4 there is no five-support and the computation is instead the four-base occupation table alone.

Three archive inputs: the [early tournament four-step spectral readers](https://github.com/eliottcassidy2000/math/commit/5e4c2c1c4cf1cdf8fd6c388c89b6bdbe16ddeb39) suggest searching for a sparse set of discriminating coordinates; the [odd-order switch indicator](https://github.com/eliottcassidy2000/math/commit/22a781f67bf0cd3e98b70a77ba9171978e86cbf2) suggests eliminating invariants constant on a switching class before computing rank; the [bounded-round Smith prefixes](https://github.com/eliottcassidy2000/math/commit/358a34504833752eb01eaecc1806bfb40908ca0d) motivate specifying the fixed read bank separately from the full vector.

## Replay

Uses Ramanujan's canonical refinement and occupation counter. Enumerates all labeled four- and five-vertex bases, reduces to 4 and 12 isomorphism classes, and performs rank tests over the rationals via integer elimination.

```js
function canon(M){
 const n=M.length;
 function refine(P){
  for(;;){
   const Q=[];
   for(const C of P){
    const D=new Map();
    for(const v of C){
     const s=P.map(B=>B.reduce((a,u)=>a+M[v][u],0)).join("");
     if(!D.has(s))D.set(s,[]);D.get(s).push(v);
    }
    for(const s of [...D.keys()].sort())Q.push(D.get(s));
   }
   if(Q.length===P.length)return Q;
   P=Q;
  }
 }
 function rec(P){
  P=refine(P);
  const j=P.findIndex(C=>C.length>1);
  if(j<0){
   const L=P.map(C=>C[0]);let h=0;
   for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)h=2*h+M[L[a]][L[b]];
   return h;
  }
  let best=Infinity;
  for(const v of P[j])best=Math.min(best,rec([...P.slice(0,j),[v],P[j].filter(u=>u!==v),...P.slice(j+1)]));
  return best;
 }
 return rec([Array.from({length:n},(_,i)=>i)]);
}


function make(n,mask){const B=Array.from({length:n},()=>Array(n).fill(0));let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){B[i][j]=(mask>>k++&1)?-1:1;B[j][i]=-B[i][j]}return B;}
function counts(B,w,d,k=-1,score=false){
 const n=B.length,c=new Map(),M=Array.from({length:2*n},(_,a)=>Array.from({length:2*n},(_,b)=>{
  const i=a>>1,j=b>>1, s=1-2*(a&1),t=1-2*(b&1),e=1-2*(w>>i&1);
  return i===j?Number(a!==b&&s*e===1):Number(B[i][j]*s*t===1);
 }));
 function go(A,i){if(A.length===d){if(k>=0&&A.filter(a=>!(a%2)&&A.includes(a+1)).length!==k)return;const x=score?A.map(a=>A.reduce((q,b)=>q+M[a][b],0)).sort((a,b)=>a-b).join(''):canon(A.map(a=>A.map(b=>M[a][b])));c.set(x,(c.get(x)||0)+1);return}
  for(;i<=2*n-d+A.length;i++)go([...A,i],i+1);
 }go([],0);return c;
}
function cyclic(B,w){
 const n=B.length, e=i=>1-2*(w>>i&1);
 let c=0;for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(B[k][i]*B[k][j]*e(i)*e(j)===1)c++;
 return n*(n-1)*(n-2)/6-c/2;
}


const adj=B=>B.map(r=>r.map(x=>+(x===1)));
const sw=(B,w)=>B.map((r,i)=>r.map((x,j)=>x*((w>>i&1)===(w>>j&1)?1:-1)));
const cls=B=>Math.min(...Array.from({length:1<<B.length},(_,w)=>canon(adj(sw(B,w)))));
const repr=n=>{const ans=new Map;for(let h=0;h<1<<(n*(n-1)/2);h++){const B=make(n,h),k=canon(adj(B));if(!ans.has(k))ans.set(k,[h,B]);}return ans};
function sub4(B){const r=new Map;for(let i=0;i<B.length;i++){const C=adj(B.filter((_,j)=>i!==j).map(r=>r.filter((_,j)=>j!==i))),k=canon(C);r.set(k,(r.get(k)||0)+1);}return r;}

const five=[...repr(5)],four=[...repr(4)];
if(five.length!==12||four.length!==4)throw Error('small base census');
const loc5=new Map(five.map(([k,[_,B]])=>[k,counts(B,0,7,2)]));
const loc4=new Map(four.map(([k,[_,B]])=>[k,counts(B,0,7,3)]));
const classes=five.map(([k,[_,B]])=>cls(B));if(String([...new Set(classes)].sort())!=="0,5")throw Error('switching classes');
const U=[...new Set([...loc5.values(),...loc4.values()].flatMap(M=>[...M.keys()]))].sort((a,b)=>a-b);
const anchor=new Map(five.map(([k,[_,B]])=>[k,sub4(B)]));
const Z=[],T=[];
for(let i=0;i<five.length;i++){
 const k=five[i][0],c=classes[i];
 Z.push(U.map(t=>(loc5.get(k).get(t)||0)-(loc5.get(c).get(t)||0)));
 T.push(U.map(t=>four.reduce((s,[h])=>s+((anchor.get(k).get(h)||0)-(anchor.get(c).get(h)||0))*(loc4.get(h).get(t)||0),0)));
}
const ix=[65537,66081,82593,133122,135174,139302].map(x=>U.indexOf(x));
function rank(A){
 A=A.map(r=>r.map(BigInt));let r=0;
 const abs=x=>x<0n?-x:x,gcd=(a,b)=>b?gcd(b,a%b):abs(a);
 for(let j=0;j<A[0].length;j++){
  let i=A.findIndex((v,i)=>i>=r&&v[j]!==0n);if(i<0)continue;
  [A[r],A[i]]=[A[i],A[r]];
  for(i=r+1;i<A.length;i++)if(A[i][j]){
   const u=A[r][j],v=A[i][j];for(let k=j;k<A[0].length;k++)A[i][k]=u*A[i][k]-v*A[r][k];
   const d=A[i].slice(j+1).reduce(gcd,0n);if(d>1n)for(let k=j+1;k<A[0].length;k++)A[i][k]/=d;
  }
  r++;
 }return r;
}
if(T.some(v=>ix.some(j=>v[j]!==0))||rank(Z.map(r=>ix.map(j=>r[j])))!==6||
   rank(Z.map((r,i)=>r.concat(T[i])))!==6)throw Error('six-read factorization');
const B=make(5,40),P=sub4(B),Q=sub4(sw(B,2));
if(String([...P].sort())!==String([...Q].sort())||counts(B,0,7).get(204839)!==6||counts(B,2,7).get(204839)!==4)throw Error('witness');
```
