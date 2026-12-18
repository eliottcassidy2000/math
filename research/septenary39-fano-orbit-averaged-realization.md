# The septenary Fano transport is realizable after rational averaging

The [balanced width-39 marked Fano law](https://github.com/eliottcassidy2000/math/blob/8215b881750260ae694d7c17425a836d2c0a2b73/research/septenary-balanced39-simple-deficit-and-alternating-rectangles.md) fixes the complete triple-transport matrix. It has an exact **positive rational realization**: five permutation orbits under the dual Fano action, with total weights 7,7,4,14,7, give exactly the required matrix. In particular there cannot be a linear separating inequality valid for individual permutations that rejects the target at total mass 39. This does not imply a bank of 39 unweighted rows; integrality is the remaining issue for the prescribed target.

Identify the seven labels on each shore with nonzero bit vectors in F₂³ and let G=GL(3,2), acting on permutations by f → L^(−T) f L^(−1). This action preserves point-line orthogonality and the target. In label order 1,…,7, use seeds and total orbit weights
```
7 : 1, 2, 4, 5, 3, 6, 7
7 : 1, 2, 4, 3, 5, 7, 6
4 : 2, 1, 4, 3, 5, 7, 6
14 : 1, 2, 5, 7, 6, 3, 4
7 : 1, 2, 3, 4, 5, 7, 6
```
Spread each seed's weight uniformly over all 168 group elements (if several produce the same permutation, add their weights). The target entries are 1 plus the surplus indicator: for a source Fano line use zero-sum target triples hitting each at degree one; for a nonline use the degree patterns (2,2,2) and (0,1,1). The following replay checks every one of the 1,225 entries with integers, after multiplying through by 168. Summing over all source and target triples containing a specified point or pair recovers the corresponding transport matrices as well, by division by constant binomial coefficients.

```js
const W=[[7,[1,2,4,5,3,6,7]],[7,[1,2,4,3,5,7,6]],[4,[2,1,4,3,5,7,6]],[14,[1,2,5,7,6,3,4]],[7,[1,2,3,4,5,7,6]]];
const T=[];for(let a=1;a<8;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<8;c++)T.push([a,b,c]);
const ix=new Map(T.map((s,i)=>[s.join(),i]));
const dot=(a,b)=>((a&b).toString(2).split("1").length-1)%2;
const id=s=>ix.get(s.slice().sort((a,b)=>a-b).join());
const M=T.map(S=>{const d=Array.from({length:8},(_,v)=>S.reduce((n,x)=>n+(!dot(x,v)),0));
return T.map(R=>1+Number((S[0]^S[1]^S[2])===0
  ? ((R[0]^R[1]^R[2])===0&&R.every(v=>d[v]===1))
  : ["222","011"].includes(R.map(v=>d[v]).sort().join(""))));});
const A=Array.from({length:35},()=>Array(35).fill(0));let n=0;
for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++){
 const L=Array.from({length:8},(_,x)=>(x&1?a:0)^(x&2?b:0)^(x&4?c:0));
 if(new Set(L).size!==8)continue;n++;
 const K=Array.from({length:8},(_,x)=>dot(x,a)+2*dot(x,b)+4*dot(x,c));
 for(const [v,f] of W)for(let j=0;j<35;j++){
  const i=id(T[j].map(x=>L[x])),k=id(T[j].map(x=>K.indexOf(f[x-1])));
  A[i][k]+=v;
 }
}
if(n!==168||A.some((a,i)=>a.some((v,j)=>v!==168*M[i][j])))throw Error("averaged target");

```

The certificate separates a fractional matching from the desired finite unweighted bank. It is consistent with the [sevenfold integer symmetry obstruction](https://github.com/eliottcassidy2000/math/blob/1db2d4f5a515978269d1e2396577fea938b693fd/research/septenary-balanced39-no-singer-sevenfold-symmetry.md): the averaging is an exact rational equality, not a sevenfold-invariant bank of 39 actual rows. No statement about unbalanced width-39 menus or realized prime phases is made.
