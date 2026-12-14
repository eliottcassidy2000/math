# Maximizing one-page edges at fixed matching number

A one-page graph is a finite simple graph in which every edge lies in exactly one triangle. The [partial-blowup matching argument for Erdős #600](https://github.com/eliottcassidy2000/math/blob/9e6ce75810799a127cae29c55aaf2aca09c91d98/research/erdos600_partial_blowup_square_root_edge_bonus_20261214.md) needs many disjoint old edges. Reversing the question gives a sharp structure theorem.

**Theorem.** For every sufficiently large k, the maximum number of edges of a one-page graph with matching number k, with no restriction on its vertex count, is
```
3 floor(k²/4).
```
Up to isolated vertices the unique extremizer starts with a balanced complete bipartite graph on k vertices and adds one private triangle-completion vertex to each of its edges. In particular k≥(2/√3)√e for large one-page graphs with k chosen as the maximum matching number. This is sharp in the matching-number problem; it neither optimizes the fixed-order discrepancy bonus nor resolves the fixed-order Erdős problem.

## Separate the two ways a triangle can consume a matching budget

Choose a [Tutte–Berge](https://homepages.cwi.nl/~lex/files/tutteb.pdf#page=1) set A, |A|=a, for which the components B_i of G−A have
```
 k=a+s,    s=Σ_i floor(|B_i|/2).
```
Let B be the union of components of size at least two and let U be the set of singleton components. Then |B|≤3s, and U is independent with no edges to B. Every triangle either owns an edge internal to A, or owns an edge internal to one of the B_i: if it has fewer than two vertices in A, the other two vertices are adjacent and hence in the same component. Because triangles own disjoint edges,
```
 e(G)/3 ≤ e(A)+Σ_i e(B_i).
```
A q-vertex induced subgraph with q≥4 has at most floor(q²/4) edges, and a triangle makes this strict if q≥7. Indeed the triangle and its incident edges cost at most q (each outside vertex touches at most one triangle vertex); delete its three vertices and induct, using Mantel in the triangle-free case. The small cases q=4,5,6 follow from this same deletion and the exact maxima on one, two, and three vertices. For q_i≤3 use the trivial counts. It follows in every size that e(B_i)≤s_i²+2s_i for s_i=floor(q_i/2). Thus Σe(B_i)≤s²+2s.

If 1≤s≤k/4, then a≥3k/4, so
```
 e(G)/3 ≤ (k−s)²/4+s²+2s
         ≤ k²/4−s(3k/16−2) < floor(k²/4)
```
for large k. This is the local, finite deficit; it is important that a triangle uses two vertices on *one* side of the Tutte separation.

For s≥k/4 we use the other ledger. Triangles involving U each use a different edge of A, so contribute at most 3e(A) edges. All remaining triangles lie inside A∪B; retaining just their edges gives another one-page graph, of order at most 3k. By the [triangle removal lemma](https://annals.math.princeton.edu/2011/174-1/p17) its edge count is o(k²), uniformly in the host. Since a≤3k/4, we obtain e(G)≤3a²/4+O(1)+o(k²)≤(27/64+o(1))k², strictly short of the proposed optimum.

## Equality and construction

Equality thus requires s=0: G−A is independent and a=k. Each triangle uses an edge in A, so the bound follows, including the floor. Equality implies e(A)=floor(k²/4). The triangle-removal induction for induced subgraphs above now shows that A is triangle-free; Mantel equality makes it balanced complete bipartite. An outside vertex with neighbors on both sides cannot touch two vertices on either side: an edge to its one opposite-side neighbor would have two triangle witnesses. An outside vertex with a neighbor on just one side has a zero-page edge and is therefore impossible. Thus each used outside vertex has precisely one contact on each side, and every old bipartite edge has exactly one such vertex.

Conversely this completion is one-page and its matching number is k. A is a vertex cover of size k, and can be matched into the private vertices by Hall's condition: any set of A-vertices has at least as many incident old bipartite edges as its size, because all its degrees in the balanced bipartite core are at least two. These old edges index different private vertices.

## Small replay of the two ledgers

The following exhausts all 156 labelled one-page graphs on orders one through six (including the empty graph at each order). It checks the charge inequality for every minimizing Tutte set, not the large-k use of removal.
```js
let checks=0;
const pop=x=>{let z=0;for(;x;x&=x-1)z++;return z};
for(let n=1;n<=6;n++){
 const E=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)E.push([a,b]);
 for(let mask=0;mask<1<<E.length;mask++){
  const L=E.filter((_,i)=>mask>>i&1),A=Array(n).fill(0);
  for(const [a,b] of L){A[a]|=1<<b;A[b]|=1<<a}
  if(L.some(([a,b])=>pop(A[a]&A[b])!==1))continue;
  const memo=[0];
  function mm(S){if(memo[S]!==undefined)return memo[S];
   const b=S&-S,i=31-Math.clz32(b),R=S^b;let ans=mm(R);
   for(let N=R&A[i];N;N&=N-1)ans=Math.max(ans,1+mm(R^(N&-N)));
   return memo[S]=ans;}
  const V=(1<<n)-1,k=mm(V);let found=false;
  for(let S=0;S<=V;S++){
   let rem=V^S,s=0,inside=0,large=0;
   while(rem){let F=rem&-rem,C=0;
    while(F){C|=F;let N=0;for(;F;F&=F-1)N|=A[31-Math.clz32(F&-F)];F=N&rem&~C;}
    rem^=C;const q=pop(C);s+=q>>1;
    if(q>1){large+=q;inside+=L.filter(([a,b])=>(C>>a&1)&&(C>>b&1)).length;}
   }
   const a=pop(S);if(a+s!==k)continue;found=true;
   const mS=L.filter(([a,b])=>(S>>a&1)&&(S>>b&1)).length;
   if(L.length/3>mS+inside||large>3*s||inside>s*s+2*s)throw Error([n,mask,S,k]);
  }
  if(!found)throw Error("Berge");checks++;
 }
}
if(checks!==156)throw Error(checks);
```
