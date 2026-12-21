# Exact fault budgets for fixed Lucas membership banks with repeats

The [fixed Lucas query family](https://github.com/eliottcassidy2000/math/blob/c71085cc6aaf2ab4dfe229ca0d62be8c78110305/research/lagrange-gilbreath-lucas-laminar-fixed-membership-bank.md) is laminar: any two yes-sets are nested or disjoint. This gives a closed formula for correcting e wrong reports and s announced erasures in a fixed bank **with repeats**. At width 64 the exact costs are **120 clean, 179 for one erasure, and 299 for one lie**. This is local table identification, not a prime-wall certificate.

## The general tree formula

Collapse queries with equal yes-sets and discard trivial queries. Organize the remaining sets by inclusion, with a root for the whole universe. A query is an edge cut; every table is marked at its smallest containing node (possibly the root). Different tables have different nodes because the query family separates them. Restrict to the minimal subtree joining the N marked nodes. Repeating a query w times is exactly setting its edge length to the nonnegative integer w; Hamming distance is path length. Write S for the sum of the degrees of the marked nodes in this subtree. For target minimum distance D=2e+s+1, the optimum is
```
floor(D/2) · S + (D mod 2) · (N−1).
```

For D=2d, put d units on each end of an edge that is marked. Every path between marks then has at least 2d units. Conversely, from each marked node the length-d ball contains d units along each incident direction, since that direction leads to another mark at distance at least 2d. These balls have disjoint interiors, giving the bound dS. This remains true with zero-length edges, by contracting them or measuring edge intervals directly.

For D=2d+1 the same assignment plus any clean fixed N−1 query bank works. Such a bank always exists: add, one at a time, a query distinguishing a currently unresolved pair. Each increases the number of distinct records. For the lower bound the closed length-d balls are now separated by at least one unit. Contract every ball. The remaining tree has integer edge lengths (both original lengths and cuts at distance d are integral), and contains N distinct marks even after contracting zero-length edges. At least N−1 positive edges remain. Add back the dS lower bound for the contracted balls. The case d=0 is included.

## Width 64 replay

The 121 tables mark 63 leaves of degree one and 58 internal nodes of degree two, so S=179. The laminar tree has 62 unmarked binary branch nodes. The following generates the literal query sets and the marked tree directly from the Lucas rows, using the known bound 0≤j<128 for representatives.

```js
function sig(s,j){
 const a=new Set();
 for(let k=0;k<j+s;k++){
  let w=0n;
  for(let i=0;i<s;i++)if(0<=k-i&&k-i<=j&&((k-i)&j)===k-i)w|=1n<<BigInt(i);
  if(w)a.add(w);
 }
 return a;
}
const T=new Map();
for(let j=0;j<128;j++){
 const a=sig(64,j);T.set([...a].map(String).sort().join(","),a);
}
const U=[...T.values()],Q=new Map();
for(let i=0;i<U.length;i++)for(const w of U[i])Q.set(w,(Q.get(w)||0n)|(1n<<BigInt(i)));
const root=(1n<<BigInt(U.length))-1n;
const A=[...new Set(Q.values())].filter(x=>x!==root).concat(root);
const C=A.map(()=>[]);
for(let i=0;i+1<A.length;i++){
 let p=A.length-1;
 for(let j=0;j<A.length;j++)
  if(j!==i&&(A[j]&A[i])===A[i]&&(A[p]&A[j])===A[j])p=j;
 C[p].push(i);
}
let S=0,M=0;
for(let i=0;i<A.length;i++){
 const leftover=C[i].reduce((x,j)=>x^A[j],A[i]);
 if(leftover){
  if(leftover&(leftover-1n))throw Error("unseparated");
  M++;S+=C[i].length+(i+1!==A.length);
 }
}
if(M!==121||S!==179||A.length!==183)throw Error([M,S,A.length]);
```

The extra cost beyond a singleton-query code is not explained by the number of tables alone. Fifty-eight tables are internal marked points of the inclusion tree and must be protected in both directions.
