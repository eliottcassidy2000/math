# The first cyclic tournaments invisible to rounded power traces

Let A be the unweighted 0–1 adjacency matrix of a tournament. Compare the infinite trace list tr(A^m), m≥1, with the zero list of a transitive tournament of the same size, not with a skew-sign adjacency matrix. The [determinant/logarithmic derivative criterion](https://github.com/eliottcassidy2000/math/commit/120688ed0ff75cf0f0ee5a43724f647eedefcf1d) applies to every p-adic precision. Here it gives exact minimum sizes at several small moduli:

| Modulus | First nontransitive tournament size with all traces zero |
|---:|---:|
| 2 | 4 |
| 3 | 3 |
| 4 | 6 |
| 5 | 5 |
| 8 | 9 |
| 9 | 9 |

In particular the 27-vertex example is not needed just to hide nontransitivity modulo 9. Take **three directed triangles**, with all interblock edges pointing forward. The determinant det(I−tA) is (1−t³)³, and every trace with positive length divisible by three is exactly 9; all other traces are zero. The determinant nevertheless has a unit coefficient at t⁹. The least size follows from the exhaustive check below. The six-vertex minimum modulo four has two isomorphism classes, with determinants 1−8t³−12t⁴−8t⁵−2t⁶ and 1−8t³−9t⁴−12t⁵−4t⁶, respectively.

## Why finitely many exact checks suffice

Write det(I−tA)=1+Σ c_j t^j. Its constant term is 1, so it is invertible over formal power series mod p^r. The normalized trace series is −t D'(t)/D(t), hence all traces vanish mod p^r exactly when every j c_j vanishes mod p^r. The program computes integer c_j by Newton's identities from exact powers through length n, not by dividing rounded traces.

There is a complete recursive isomorphism census: every n+1 tournament is an extension of some representative at n, and all possible incidence masks of the new vertex are tried. Canonicalization sorts vertices by outdegree, enumerates permutations within equal-degree groups, and takes the least adjacency bitstring; no equivalence other than isomorphism is quotiented out. Prefix values are nonnegative and only increase, so the search can prune above the best key. It was checked through all 6,880 order-eight classes. Nontransitive really is equivalent to D≠1 here: if nontransitive there is a directed triangle, and c_3 is minus the number of such triangles. For both moduli eight and nine there are none through order eight. Filtering all one-vertex extensions of those order-eight classes gives exactly **8 nontransitive classes modulo eight and 23 modulo nine** at the first size, nine vertices. For modulus eight the two normalized determinants in the eight classes occur with multiplicities 2 and 6. One explicit witness has row masks [96,193,67,135,271,414,312,341,15] (bit j marks an outgoing edge to the zero-based vertex j), with determinant 1−24t³−62t⁴−120t⁵−140t⁶−104t⁷−44t⁸−8t⁹.

## One backward edge is usually visible

The [near-transitive determinant formula](https://github.com/eliottcassidy2000/math/commit/dc318274e8a5c263daf5a09b47364407144b79fa) describes reversing only the edge from 1 to j on a transitive spine (j≥3). Every nontrivial cycle must use that edge, choosing k−2 intervening vertices for length k, and no two cycles can be vertex-disjoint. Thus c_k=−binom(j−2,k−2) for 3≤k≤j, and all other nonconstant coefficients vanish. In particular for j≥4, invisibility mod p at odd p would require p|j from c_j=−1, but p cannot then divide (j−1)(j−2), violating the condition at k=j−1. At p=2 this graph is invisible mod 2 precisely for even j: then binom(j−2,k−2) is even whenever k is odd since (1+x)^(j−2) has just even exponents mod 2. It cannot be invisible mod 4: j would be divisible by four, but 3c_3=−3(j−2) then has valuation one. The separate j=3 triangle is invisible mod 3 and not mod 9. Thus repeated blocks or another architecture, not just one long reversed arc, are needed at each higher precision.

## Exact replay

For order nine the prefilter uses c₃=−[binom(9,3)−Σ_v binom(d_out(v),2)]. It also computes 2·(# directed four-cycles) by summing over unordered pairs {i,j} the product of the numbers of directed two-step paths i→j and j→i. Each four-cycle is counted at its two opposite pairs and c₄ is minus its number. Thus the prefilter checks necessary divisibilities before the full integer determinant. No candidate passing the determinant criterion is skipped.

```js
const assert=(x,m)=>{if(!x)throw Error(m)};
function ext(T,mask){
 const n=T.length, U=T.slice();U.push(0);
 for(let i=0;i<n;i++) if(mask>>i&1)U[i]|=1<<n;else U[n]|=1<<i;
 return U;
}
function canon(T){
 const n=T.length, groups=Array.from({length:n},()=>[]);
 for(let i=0;i<n;i++) {let x=T[i],s=0;for(;x;x&=x-1)s++;groups[s].push(i);}
 const L=groups.flat(), end=[];let s=0;for(const g of groups){s+=g.length;for(let i=0;i<g.length;i++)end.push(s);}
 let min=Infinity;
 function rec(p,w){
  if(w>=min)return;
  if(p===n){min=w;return;}
  for(let k=p;k<end[p];k++){
   [L[k],L[p]]=[L[p],L[k]];
   let z=0;for(let i=0;i<p;i++)z=(z<<1)|(T[L[i]]>>L[p]&1);
   // Prefix is stored in the most significant bits of the eventual key.
   rec(p+1,w+z*2**((n*(n-1)-p*(p+1))/2));
   [L[k],L[p]]=[L[p],L[k]];
  }
 }
 rec(0,0);return min;
}
function poly(T){
 const n=T.length, M=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 const tr=[0], C=[1];
 for(let k=1;k<=n;k++){
  for(let i=0;i<n;i++){
   const a=new Array(n).fill(0);
   for(let j=0;j<n;j++)if(M[i][j])for(let h=0;h<n;h++)if(T[j]>>h&1)a[h]+=M[i][j];
   M[i]=a;
  }
  tr.push(M.reduce((s,r,i)=>s+r[i],0));
  let z=0;for(let j=1;j<=k;j++)z+=tr[j]*C[k-j];
  assert(z%k===0,'Newton division');C.push(-z/k);
 }
 return C;
}
const v=(k,p)=>{let a=0;while(k%p===0){a++;k/=p;}return a;};
const blind=(C,p,r)=>C.slice(1).every((c,i)=>c%p**Math.max(r-v(i+1,p),0)===0);
const expected=[0,1,1,2,4,12,56,456,6880];
let boards=[[0]];const out=[];
for(let n=1;n<=8;n++){
 assert(boards.length===expected[n],'isomorphism counts');
 const cs=boards.map(poly);
 out.push([n,boards.length,...[ [2,1],[2,2],[2,3],[3,1],[3,2],[5,1] ].map(([p,r])=>cs.filter(C=>C.some((a,i)=>i>0&&a)&&blind(C,p,r)).length)]);
 if(n===8)break;
 const next=new Map();for(const T of boards)for(let m=0;m<1<<n;m++){const U=ext(T,m),b=canon(U);if(!next.has(b))next.set(b,U);}
 boards=[...next.values()];
}
assert(JSON.stringify(out)===JSON.stringify([[1,1,0,0,0,0,0,0],[2,1,0,0,0,0,0,0],[3,2,0,0,0,1,0,0],[4,4,1,0,0,2,0,0],[5,12,3,0,0,4,0,1],[6,56,19,2,0,14,0,2],[7,456,123,12,0,46,0,4],[8,6880,1627,99,0,243,0,8]]),'census');
console.log(out);
const pieces=[[1,0,0,-8,-12,-8,-2],[1,0,0,-8,-9,-12,-4]];
for(const J of [[48,33,3,7,14,28],[40,17,35,6,13,26]]){const i=J[0]===48?0:1;assert(poly(J).join()===pieces[i].join()&&blind(poly(J),2,2),'mod-four witness');}
const W=Array.from({length:9},(_,i)=>{let z=0;for(let j=0;j<9;j++)if((i/3|0)<(j/3|0)||((i/3|0)===(j/3|0)&&(j-i+3)%3===1))z|=1<<j;return z;});
assert(poly(W).join()==='1,0,0,-3,0,0,3,0,0,-1'&&blind(poly(W),3,2),'mod-nine witness');

const candidates=[new Map(),new Map()];
const testSpec=[[3,2],[2,3]];
const pc=Array.from({length:512},(_,i)=>i.toString(2).split('1').length-1);
for(const T of boards)for(let m=0;m<256;m++){
 const U=ext(T,m);
 let c3=84;for(const a of U){const d=pc[a];c3-=d*(d-1)/2;}
 if(!c3||c3%3&&c3%8)continue;
 const V=Array.from({length:9},(_,i)=>511^U[i]^(1<<i));
 let twice=0;
 for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)twice+=pc[U[i]&V[j]]*pc[U[j]&V[i]];
 const cspec=testSpec.map(([p,r])=>c3%p**(r-v(3,p))===0&&twice%(2*p**(r-v(4,p)))===0);
 if(!cspec.some(Boolean))continue;
 const C=poly(U);
 for(let j=0;j<candidates.length;j++)if(cspec[j]&&blind(C,...testSpec[j]))candidates[j].set(canon(U),{U,C});
}
assert(candidates.map(z=>z.size).join()==='23,8','order-nine collision counts');
const types=new Map();for(const {C} of candidates[1].values()){const key=C.join();types.set(key,(types.get(key)??0)+1);}
assert([...types.values()].sort().join()==='2,6','mod-eight determinant counts');
console.log(candidates.map(z=>z.size), [...types]);
```
