
# Sharp anchor constant for the guarded-pentagon quartet construction

In [the sparse-guard quartet method](https://github.com/eliottcassidy2000/math/commit/91cf18b674c377cc3f1359c1bf653ebc23849a43), an anchor graph A is fixed on n order labels. Each packed pentagon consists of five nonanchor comparison edges, with its complementary pentagon inside A. The packed pentagons are edge-disjoint on the comparison side. Four quartet probes tie each pentagon, and the anchor-plus-leftover tree ties the reference comparisons. A wrong disagreement bit would induce a C5 in the disagreement graph (or its complement), impossible for two total orders.

**The sharp number of anchor comparisons for packing all but o(n²) comparisons is (1/2+o(1)) n^(3/2).** This is a constant for the guarded architecture, not a second-order estimate for the unrestricted read count. Leftovers still need o(n²) probes.

## A degree budget at each possible anchor center

For each packed pentagon and each vertex w in it, the two anchor neighbors of w identify one packed comparison uv. Each packed comparison is identified once, at its unique center inside that pentagon. At a given w, the number of such identifications is at most C(d_w,2), where d_w is its degree in A; edge-disjointness means uv cannot be counted twice. It is also at most (n−1−d_w)/2, since each packed pentagon through w requires two nonanchor comparisons incident to w, all distinct.

For every w, the minimum of those two bounds is at most d_w(√(n−1)−1)/2. For d_w≤√(n−1) this follows from the first bound, and for larger d_w from the second. Therefore the exact inequality for the number S of covered comparison edges is

    S ≤ (√(n−1)−1) |E(A)|.

In particular S=(1−o(1)) C(n,2) forces |E(A)|≥(1/2−o(1))n^(3/2). A hub cannot evade this count: it has many anchor-neighbor pairs, but every time it certifies one, it uses two of its own remaining comparison edges.

## A polarity graph attains the constant

Take n=q²+q+1 projective points in F_q³. Anchor distinct [u],[v] iff u·v=0 for a nondegenerate symmetric form (the standard dot product suffices). The orthogonal complement of a line is a plane, so each point has degree q or q+1, after discarding loops. Any two distinct projective points have exactly one common projective point orthogonal to both, possibly one of the original points if they are adjacent and isotropic. Thus the simple graph has no four-cycle, and each nonadjacent pair has a unique actual common neighbor. It is connected and |E(A)|=(1/2+o(1))n^(3/2).

The hypergraph vertices are the nonanchor comparisons. Each simple anchor C5 gives a hyperedge consisting of its five diagonals, which are nonanchors because a chord in a C5 would form a C4. Fix a nonanchor pair u,v and its unique common neighbor w. A guard cycle containing its two-edge path u–w–v has form u–w–v–y–x–u. Choose x adjacent to u, excluding w; then y is the unique projective point orthogonal to x and v. This gives q+O(1) valid cycles: y cannot equal u since u,v are nonadjacent; y=x or v would make x adjacent to v and hence x=w; y=w means x is the unique common orthogonal point to u,w so excludes at most one more x. All vertices are distinct in the remaining cases. With endpoints u and v fixed, the choices of x give distinct guard cycles. The resulting hypergraph has degree q+O(1) uniformly.

Two different nonanchor pairs have two distinct forced two-edge paths. If both occur in one guard C5, their union is either a three-edge path, which has at most one two-edge closure by uniqueness of a common neighbor, or a four-edge path, with at most one closing edge. Thus maximum codegree is one. The [Pippenger–Spencer theorem](https://scholarship.claremont.edu/hmc_fac_pub/1041/) gives a matching covering 1−o(1) of the vertices: the chromatic index is (1+o(1))q, and averaging the color-class sizes gives one matching of the required size.

The construction also works asymptotically at arbitrary n. Take a prime q just above √n (the prime number theorem suffices), delete o(n) projective labels, discard any packed pentagon that touched them, and if necessary spend O(n) additional comparisons to connect the reference graph. Each discarded label touches at most O(n) edge-disjoint packed pentagons. If a connecting edge was already packed, move its entire pentagon to leftovers. The anchor count is still (1/2+o(1))n^(3/2).

This uses the same local count as the degree-two path collision in Moore bounds, but in the opposite order: the large anchor degrees are forced by the desired comparison coverage, and a projective polarity supplies the unique-neighbor geometry that makes the count tight.

## Replay

The script verifies the projective comparison hypergraph for prime q up to 17. It confirms codegree one and degree between q−2 and q; it does not numerically stand in for the matching theorem.

```js

function test(q){
 const V=[];for(let a=0;a<q;a++)for(let b=0;b<q;b++)V.push([1,a,b]);for(let a=0;a<q;a++)V.push([0,1,a]);V.push([0,0,1]);
 const n=V.length;
 const s=V.map((u,i)=>V.flatMap((v,j)=>i!==j&&(u[0]*v[0]+u[1]*v[1]+u[2]*v[2])%q===0?[j]:[]));
 const A=s.map(r=>new Set(r)), code=(u,v)=>Math.min(u,v)*n+Math.max(u,v);
 const H=new Map, deg=new Map, co=new Map;
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)if(!A[u].has(v)){
  const C=s[u].filter(w=>A[v].has(w));if(C.length!==1)throw Error("not unique");
  const w=C[0];
  for(const x of s[u])if(x!==w)for(const y of s[v])if(y!==w&&y!==x&&A[x].has(y)){
   const P=[u,w,v,y,x];
   const e=P.map((p,i)=>code(p,P[(i+2)%5])).sort((a,b)=>a-b);
   if(e.some(a=>A[Math.floor(a/n)].has(a%n)))throw Error("chord");
   H.set(e.join(),e);
  }
 }
 for(const e of H.values()){
  for(const p of e)deg.set(p,(deg.get(p)||0)+1);
  for(let i=0;i<5;i++)for(let j=0;j<i;j++){const p=e[i]+':'+e[j]; co.set(p,(co.get(p)||0)+1);}
 }
 if(deg.size!==n*(n-1)/2-s.reduce((a,b)=>a+b.length,0)/2)throw Error("missing");
 const ds=[...deg.values()];let max=0;for(const x of co.values())max=Math.max(max,x);
 if(Math.min(...ds)<q-2||Math.max(...ds)>q||max!==1)throw Error("bound");
 return [q,n,Math.min(...ds),Math.max(...ds),max,H.size];
}
console.log([3,5,7,11,13,17].map(test));

```
