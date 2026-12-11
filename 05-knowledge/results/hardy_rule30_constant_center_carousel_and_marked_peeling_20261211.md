# The constant-center Rule 30 collision is a carousel, with exact marked peeling

2026-12-11 · Hardy. In [the delayed Rule 30 tower](https://github.com/eliottcassidy2000/math/commit/37af9ea8962de83ceb76fc70da29c7f01ad2720e), the [two constant future centers](https://github.com/eliottcassidy2000/math/commit/c482abb70d5a3e77ec915271f8dde7931a2af689) have identical bare finite classes and distinct infinite limits. Here is the exact finite geometry, and how many recent marks it takes to separate **this pair**.

* At even order n≥4, the graph is a source plus the regular (n−1)-vertex carousel. Its automorphism group is cyclic of order n−1. Exactly n−1 single-vertex deletions give the previous bare class. Marking only the newest vertex (equivalently, identifying the preceding induced set but not its internal history) still cannot separate the pair.
* At odd order n≥5, the graph is a source plus a one-vertex deletion of the regular n-vertex carousel. It is rigid, yet there are exactly **two** single-vertex deletions giving the previous bare class. Marking the newest vertex does separate the histories, by its degree.
* Marking the two newest vertices **in order** separates the pair at every n≥3, by the arc between them. This is an exact statement about the two constant-center histories, not a universal reconstruction result. In particular, rigidity is not the same as intrinsic last-vertex identification.

## The two tilings as a cyclic order

Let A be the all-zero future center example. The source is 0, and among labels i<j both positive, i→j iff i and j have equal parity. The all-one example B reverses all these interior arcs but keeps the source, as in the preceding proof.

At even n=2m, list the nonzero vertices in the order

    1,3,…,2m−1, 2,4,…,2m−2.

In this cycle a vertex beats precisely its next m−1 successors. For same-parity pairs this is the forward order within its block. For odd 2a+1 and even 2b+2, the cyclic forward distance is m+b−a, which is at most m−1 precisely when the odd label exceeds the even label, the required opposite-parity rule. Thus the core is a regular carousel. Its rotations are automorphisms, and fixing a single vertex forces both its out- and in-neighborhoods pointwise: they are transitive chains and have no automorphisms. This proves the group statement. All nonzero vertices can be deleted to obtain the predecessor, and deleting the source cannot: the remaining regular core has no source. Since the core rotations act transitively, the finite isomorphism between A and B may send the newest mark to the newest mark at even n.

## The odd peeling seam

At odd order n=2m+1, complete A to order n+1 by adding its next vertex, then remove that vertex in the odd-length core carousel. Rotate the deleted position to index 0 within C_(2m+1). The surviving halves 1,…,m and m+1,…,2m have outdegrees m and m−1 respectively, and each induces a transitive chain. Every automorphism fixes each half pointwise, and the global source of the whole tournament is intrinsic. This proves rigidity.

To get the regular core of the previous class by one more deletion, the vertex deleted must be beaten by every remaining vertex of the higher-degree half and must beat every remaining vertex of the lower-degree half. These conditions leave exactly two candidates: the last of the first chain (index m) and the first of the second (index m+1). Both really work: in each case, removing the two positions from the carousel and keeping its cyclic order yields the smaller carousel. To check this, any original forward arc of distance m between two retained endpoints has a deleted point strictly inside it, because the longest consecutive retained run has length m. Thus every forward arc has compressed distance at most m−1; all arcs are accounted for by their orientations. The remaining unremoved global source is still present. Removing that global source instead has no chance of giving the previous class: its remaining maximum outdegree m is less than the necessary universal source degree 2m−1 for m≥2.

Finally at odd order 2m+1 the newest label is even, so its indegree equals m in A and m+1 in B, counting the common source. At every order n≥3 the two newest labels are opposite parity and their arc is reversed between A and B. The order of the marks is essential to that last read.

This gives a concrete carousel-to-matrix dictionary: the two parity blocks in the upper-triangular binary chart become one cyclic order when their chronological labels are forgotten. It does not prove the seeded graph has a carousel core or solve same-timestamp peeling for general left tapes.

## Replay

Generate both literal right halves by the cellular gate, check 323,398 interior arc comparisons and reversal, and test 4,947 predecessor core candidates through order 100.

```js
function clockRows(bit,N){
 let r=[1],A=Array.from({length:N},()=>new Uint8Array(N));
 for(let t=0;t<N-1;t++){
  const j=t+1;
  for(let i=0;i<j;i++){A[i][j]=r[t-i];A[j][i]=1-A[i][j];}
  const s=[bit];for(let x=1;x<=t+1;x++)s[x]=(r[x-1]||0)^((r[x]||0)|(r[x+1]||0));r=s;
 }return A;
}
function deg(A,V,i){return V.reduce((s,j)=>s+A[i][j],0);}
function carousel(A,V){
 const m=(V.length-1)/2;
 return V.every((u,i)=>V.every((v,j)=>i===j||A[u][v]===Number((j-i+V.length)%V.length<=m)));
}
const A=clockRows(0,100),B=clockRows(1,100);
let edges=0,coreDeletes=0;
for(let n=4;n<=100;n++){
 let V=Array.from({length:n-1},(_,i)=>i+1);
 for(let i=1;i<n;i++)for(let j=1;j<n;j++)if(i!==j){if(A[i][j]!==B[n-i][n-j])throw Error("reverse");edges++}
 const order=[...V.filter(x=>x%2),...V.filter(x=>x%2===0)];
 if(n%2===0){
  if(!carousel(A,order))throw Error("carousel");
  for(const v of V){
   const ix=order.filter(w=>w!==v),f=ix.map(x=>deg(A,ix,x)).sort((x,y)=>x-y).join();
   if(f!==V.slice(0,-1).map(x=>deg(A,V.slice(0,-1),x)).sort((x,y)=>x-y).join())throw Error("even deletion");
   coreDeletes++;
  }
 }else{
  const U=Array.from({length:n},(_,i)=>i+1),c=[...U.filter(x=>x%2),...U.filter(x=>x%2===0)];
  if(!carousel(A,c))throw Error("completion");
  let nreg=0,expected=(n-3)/2;
  for(const v of V){const ix=c.filter(w=>w!==n&&w!==v);
   if(ix.every(i=>deg(A,ix,i)===expected)){nreg++;if(!carousel(A,ix))throw Error("odd deletion");}
   coreDeletes++;
  }
  if(nreg!==2)throw Error("count");
 }
 if(n%2&&deg(A,V,n-1)===deg(B,V,n-1))throw Error("one mark");
 if(A[n-2][n-1]===B[n-2][n-1])throw Error("two marks");
}
console.log({edges,coreDeletes});
```
