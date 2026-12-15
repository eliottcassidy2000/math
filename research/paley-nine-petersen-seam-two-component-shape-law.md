# Once the Petersen seam disconnects, its component sizes are not uniform

The [nine-clock seam marginal](https://github.com/eliottcassidy2000/math/blob/b4d85904c04a86c0383df564c07480efe31b8291/research/paley-nine-petersen-seam-and-vertex-degree-laws.md) gives the number X of crossing switches in a uniform spanning tree of KG(6,2). Retaining the **shape of one deletion**, rather than comparing two deletions, gives the following conditional law. At X=6 the Petersen forest has exactly two components, and its smaller component size has the distribution
```
size             1       2       3       4       5
integer weight   36000   30240   23310   15120   9330       (divide by 114000)
```
In particular an isolated piece occurs with probability 6/19. Conditional on a 5–5 split, both components are pentagons with probability 225/311; this is not a uniform draw from the balanced partitions.

## The actual bridge mark

Let S,T partition the ten Petersen vertices and let τ(S),τ(T) be the tree counts of their induced graphs, interpreted as zero for a disconnected part. For each of the five removed pieces i write d_i(S) for the number of its six allowed Petersen neighbors in S. A tree with this exact induced partition chooses one tree on each part, then chooses **one** of the five outside pieces to bridge them; every other outside piece has one edge and six choices. Thus its unnormalized conductance weight, after removing the common factor 6^4, is
```
τ(S) τ(T) · Σ_i d_i(S)(6−d_i(S)).
```
The five bridge opportunities must stay named until the product is formed. For S of size s, if deg_i is the degree of symbol i in the five-symbol pair diagram of S then d_i(S)=s−deg_i. The bridge sum is 18s−Σ_i d_i². Sizes 1 through 4 with both components connected have bridge weights 15,28,37,42 respectively; size 5 has weights 43 for the 60 nonpentagon splits and 45 for the six complementary pentagon splits. In that last case the latter contribute 6·5²·45=6750 out of 9330. This is a concrete shape loss even after the two sizes are supplied.

As a check, the common-factor total 114000 is 57 times τ(Petersen)=2000. Dividing by six to compare with the connected event gives the probability ratio 19/2, exactly the linear-to-constant coefficient ratio of the earlier binomial law for X−5.

More generally, condition on a complete partition into c connected induced pieces. Their internal spanning trees are uniform and independent conditional on the partition, but the partition itself is weighted by their tree counts times the spanning-tree count on the quotient bipartite multigraph between those c pieces and the five outside pieces. Its labeled multiplicities are d_i(S_j). This quotient determinant accounts for all possible ways the outside pieces can connect the internal components; it cannot be reconstructed from c alone.

## The ten-divisor comparison has a precise obstruction

The [folded divisor plane of p²qr](https://github.com/eliottcassidy2000/math/blob/ea44263007b02dc5052521b4346844794bf6e033/01-canon/theorems/THM-4733-divisor-plane-of-p2qr-versus-the-marked-path-tiling-cube-3-4-3-and-4-2-4-reflections.md) also has ten objects; [F=S+U](https://github.com/eliottcassidy2000/math/blob/99181f1707aff5f8323e21f1cfa86527a3413af1/05-knowledge/results/collatz_mod6_20260917_divisor_balance_family.md) splits them into seven squarefree and three nonsquarefree proper divisors. But no labeling of the Petersen vertices by these divisors can make divisor complementation an automorphism. Divisor complementation is a fixed-point-free involution, whereas every nonidentity involution on the five symbols fixes at least one pair. The fact that all Petersen automorphisms act on those symbols follows directly: the five symbol-stars are exactly the independent sets of size four. Indeed an intersecting family of two-element sets without a common symbol is contained in a triangle and has at most three members. An automorphism permutes the five stars and each vertex is their pairwise intersection. Thus the folded divisor action cannot be silently reused to split the seam. The shared count is a useful comparison, not an identification.

## Exact replay on the 10 named pairs

```js
function replay(){
const V=[];for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)V.push((1<<a)|(1<<b));const E=V.map((a,i)=>V.map((b,j)=>i!==j&&!(a&b)));
const pop=x=>{let n=0;for(;x;x&=x-1)n++;return n};
function det(A){A=A.map(r=>r.map(BigInt));let d=1n,sign=1n;for(let i=0;i<A.length-1;i++){if(A[i][i]===0n){const j=A.findIndex((r,j)=>j>i&&r[i]);if(j<0)return 0n;[A[i],A[j]]=[A[j],A[i]];sign=-sign;}const p=A[i][i];for(let j=i+1;j<A.length;j++)for(let k=i+1;k<A.length;k++)A[j][k]=(A[j][k]*p-A[j][i]*A[i][k])/d;d=p;}return A.length?sign*A.at(-1).at(-1):1n;}
function ids(m){return V.flatMap((_,i)=>m>>i&1?[i]:[]);}
function tau(I){return det(I.slice(1).map(i=>I.slice(1).map(j=>i===j?I.filter(k=>E[i][k]).length:E[i][j]?-1:0)));}
let out={},detail={};let total=0n;
for(let m=1;m<1023;m++){let s=pop(m);if(s>5||s===5&&!(m&1))continue;
const I=ids(m),J=ids(1023^m),t=tau(I)*tau(J);if(!t)continue;
const D=Array.from({length:5},(_,k)=>I.filter(i=>!(V[i]>>k&1)).length),w=D.reduce((a,d)=>a+d*(6-d),0);
const a=out[s]??=[0,0n,0n];a[0]++;a[1]+=t;a[2]+=t*BigInt(w);total+=t*BigInt(w);
const b=(detail[s]??={})[w]??=[0,0n];b[0]++;b[1]+=t;}
return {out,detail,total,tau:tau(ids(1023))};
}
const r=replay();
if(r.total!==114000n||r.tau!==2000n||
   String(Object.values(r.out).map(v=>v[2]))!=="36000,30240,23310,15120,9330")
  throw Error("seam weights");
```
