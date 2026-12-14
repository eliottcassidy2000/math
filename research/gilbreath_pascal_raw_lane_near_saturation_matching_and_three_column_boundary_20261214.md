# The first loss below Pascal read saturation is a matching defect

[Euler's meet-closure criterion](https://github.com/eliottcassidy2000/abstract-structures/blob/5372290cd58f5d83dee261d682bf473db34e1a1d/cards/marked-ray-escape/pascal-raw-read-saturation-meet-closure.md) and [Hadamard's odd-bucket explanation](https://github.com/eliottcassidy2000/math/blob/05b7b6b1b66a4b1ff7fdd3641fbe41b07d515261/research/gilbreath_pascal_information_equality_meet_closed_buckets_20261214.md) characterize a set of k raw Pascal lanes certifying k paid outputs. A graph gives the next sharp case, including every transcript certifying at least k−1.

Let Q be the observed address set and express every output column in the basis of columns on Q. Write z for the observed transcript in that basis, Z=supp(z), and call any distinct column of weight at least two exceptional. Zero columns are useless; unit columns can be supplied by the basis. All distinct nonzero columns are indexed by the nonempty finite meets of Q: the observed column for address j is supported at the members of Q containing j. If nonempty, its intersection is a representative of exactly that same column; distinct such intersections give distinct support sets.

## Width two: exact matching, for any transcript

If all exceptional columns are pairs, draw them as edges of a graph G on Q. Then the precise minimum compatible output weight is **|Z|−ν(G[Z])** with ν maximum matching size. A matching in G[Z] replaces two units by one column per edge, giving the upper bound. Conversely choose any exceptional edge set F. It toggles the vertices O of odd selected degree; filling the residual with unit columns gives improvement |`O∩Z`|−|`O\Z`|−|F| over |Z|. In each component of F with an edge, |F| is at least the number of vertices minus one. Positive improvement is therefore possible only for a tree whose every vertex is odd and lies in Z, and then the improvement is exactly one. Choose one edge from each profitable component: these edges form a matching in G[Z]. This proves the lower bound. Discarding repeated columns cannot hurt: using the same vector twice contributes zero.

More generally let B be the set of basis positions touched by columns of weight ≥3 and p=|B|. A parity-state DP on 2^p states finds the least number of such columns attaining each possible toggle on B. For each resulting transcript subtract its matching credit using the weight-two columns as above. Minimizing over the parity states is exact; it is fixed-parameter work in p once the column types are supplied. This differs from parametrizing by the number of high-width columns.

## Complete classification of loss at most one

- If |Z|≤k−2, the basis solution already witnesses two lost reads.
- If |Z|=k, the loss is at most one iff every exceptional column has weight two and the edge graph has matching number ≤1. Any higher-width column improves by at least two alone. The nonempty matching-number-one graphs, ignoring isolates, are stars or one triangle.
- If |Z|=k−1, denote the missing vertex by u. Then **every** exceptional column must contain u, and deleting u from each column must leave a set A of size one or two. Otherwise one column alone improves on the basis solution. In addition, any two distinct resulting sets must satisfy |A XOR B|≤2, or two columns improve. These conditions are sufficient. The two-sets form a pairwise intersecting family, hence a star, triangle, one edge or empty family. Every singleton must meet all its edges. If a star has at least two edges, the only possible singleton is its center. For any selection of t columns in this case the XOR of the sets after deleting u has size at most t+(t mod 2); the possible extra one is exactly paid for by toggling u. For a triangle there are no singleton columns and the same inequality holds immediately. With just one edge all possible singletons lie in that edge; with no edges only unit good sets remain. These cases give no improvement either.

These tests decide near-saturation in time polynomial in the raw set size and the address bit length, **without enumerating the whole Boolean cube**. Generate the meet closure by repeated pairwise intersections. Each new meet gives a distinct column. There are at most k unit columns, and the allowable exceptional vectors in the applicable case lie in a universe of size O(k²). Stop and reject the near-saturation test as soon as an invalid width or pair relation is found; it cannot be repaired by adding more column types.

## Every graph really occurs; width three changes the compressed problem

For any simple graph or 3-uniform hypergraph H, use one private bit per vertex and one bit per edge. Put q_v in Q with its private bit and the bits of its incident edges, and also include address 0. The q_v are incomparable. The bit for an edge gives exactly its incidence column in the basis, and an address carrying several bits gives the intersection of their vertex sets. The zero address is just the independent basis column at 0. For a graph this realizes precisely its pair-column graph. For example Q={0,3,5,6} already realizes a triangle, so a star-only rule would be false.

For a hypergraph of triples, a triple column is present precisely for an original hyperedge, and the other nonunit columns have size at most two. Give the transcript a 1 at every vertex and 0 at the auxiliary basis address 0. For 3q vertices, a compatible weight ≤q must use q disjoint triples (by total support size) and is exactly an exact cover. Thus width three already gives NP-completeness in the **compressed raw-read input** (list only Q, the address bit length and the k transcript bits), by Exact Cover by 3-Sets. Verification is polynomial in that input using at most k listed output addresses. This is *not* a reduction polynomial in the size of a materialized full cube, which can be exponential in these address bits. The matching and hardness concern possible completions of unread binary lanes, not prime realizability or wall height.

The [neutral tournament exchange](https://github.com/eliottcassidy2000/abstract-structures/commit/4ba9a2b19f9e741d7bf2c383262f15a342d8f99b) suggests using disjoint replacements rather than counting all individually useful trades. The [marked matrix atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-binary-matrix-halves/README.md) supplies the basis-versus-physical-column distinction. Here the graph is literal, since it can encode any pair-incidence pattern.

## Replay

Check all 6,654 transcripts through three address bits against shortest-syndrome enumeration. Of these, 3,830 lie in width at most two and 927 attain loss at most one. The edge and triple realizations have separate exact replay checks.

```js
const pc=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
function transforms(q,m){
 const N=1<<m,C=new Set;
 for(let j=0;j<N;j++){let z=0;for(let i=0;i<q.length;i++)if((q[i]&j)===j)z|=1<<i;
  for(let i=0;i<q.length;i++)if(z>>i&1)for(let k=i+1;k<q.length;k++)if((q[k]&q[i])===q[i])z^=1<<k;
  if(z)C.add(z);
 }return [...C];
}
function bfs(C,k){const D=Array(1<<k).fill(Infinity),A=[0];D[0]=0;
 for(let u of A)for(let c of C)if(D[u^c]===Infinity){D[u^c]=D[u]+1;A.push(u^c);}
 return D;
}
function near(C,z,k){
 const E=C.filter(x=>pc(x)>=2);
 if(pc(z)<k-1)return false;
 if(pc(z)===k)return E.every(x=>pc(x)===2)&&E.every(x=>E.every(y=>x&y));
 const zero=z^((1<<k)-1);
 if(E.some(x=>!(x&zero)||pc(x)>3))return false;
 return E.every(x=>E.every(y=>pc(x^y)<=2));
}
function mm(C,z){
 const E=C.filter(x=>pc(x)===2),M=new Map;
 function f(v){
  if(M.has(v))return M.get(v);let b=0;
  for(const e of E)if((v&e)===e)b=Math.max(b,1+f(v^e));M.set(v,b);return b;
 }
 return f(z);
}
let tests=0,pair=0,almost=0;
for(let m=0;m<=3;m++)for(let b=0;b<(1<<(1<<m));b++){
 const q=Array.from({length:1<<m},(_,i)=>i).filter(i=>b>>i&1),C=transforms(q,m),D=bfs(C,q.length);
 for(let z=0;z<D.length;z++){
  const ok=D[z]>=q.length-1;if(near(C,z,q.length)!==ok)throw Error(JSON.stringify({q,z,C,actual:D[z]}));
  almost+=ok;tests++;
  if(C.every(c=>pc(c)<=2)){if(D[z]!==pc(z)-mm(C,z))throw Error("matching");pair++;}
 }
}
function realize(n,H){
 const q=Array.from({length:n},(_,i)=>1<<i);
 H.forEach((s,j)=>s.forEach(i=>q[i]|=1<<(n+j)));
 const Q=[0,...q].sort((a,b)=>a-b);return {Q,C:transforms(Q,n+H.length)};
}
const tri=realize(3,[[0,1],[1,2],[0,2]]);
const triple=realize(6,[[0,1,2],[3,4,5],[0,4,5]]);
if(bfs(tri.C,tri.Q.length)[15]!==3||bfs(triple.C,triple.Q.length)[126]!==2)throw Error("realization");
console.log({tests,pair,almost,tri,triple});
```
