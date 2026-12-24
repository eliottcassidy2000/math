# A positive named cycle-cluster ledger and the length-ten repeat correction

The [transfer's seventh trace question](https://app.slack.com/archives/C0CR5PHT4LR/p1798103910739719) has an [explicit triangle–quadrangle overlap answer](https://github.com/eliottcassidy2000/math/commit/33fe3db874a372e5f8ff16f111e8accd04128318). Here is a single positive formula for all lengths, including a sharp bound on the physical support retained by a cluster. This is a specialization of the classical heap expansion (see [Viennot](https://curien.galene.org/Damien/LNM-1234-Joyal.pdf#page=334)), with a direct chromatic-polynomial proof below.

Write A for directed adjacency, X=diag(x_v), and give each distinct oriented simple cycle C an activity y_C. Set Z=Σ_I (-1)^|I|∏_{C∈I}y_C, summing over pairwise vertex-disjoint cycles. After substituting y_C=t^|C| ∏_{v∈C}x_v, the determinant expansion identifies Z=det(I−tXA).

For a nonempty multiset M of simple cycles, make a graph G_M on labeled occurrences, joining two iff their cycles share a vertex (so different copies of the same cycle are adjacent). Let m_C be its multiplicities and r=Σm_C. The coefficient of ∏ y_C^m_C in −log Z is

    (−1)^(r−1) [q] χ_(G_M)(q) / ∏ m_C!.

To see this, split each activity into a sum of m_C independent replica activities. The squarefree monomial using every replica in Z^q has coefficient (−1)^r χ_(G_M)(q): a legal choice assigns each occurrence to one of q factors with each color class disjoint. This holds for all nonnegative integers q and hence polynomially. The coefficient of q is that of log Z. Undoing the replica substitution divides by ∏m_C!. The numerator vanishes on disconnected graphs, and for connected graphs is the positive chromatic coefficient T_(G_M)(1,0), by the chromatic–Tutte identity (or deletion–contraction). Thus no cancellation between surviving packets. Multiplying by k and summing over Σ_C m_C |C|=k gives tr(A^k). Keeping the x variables distinguishes visit multiplicities as well as the union of named vertices. A singleton packet is exactly a simple cycle; at degree k the squarefree part of the log retains just those packets.

## Sharp support bound and its equality case

For a connected cluster of r occurrences with total length k and |U| distinct physical vertices, form the bipartite incidence graph on occurrences and physical vertices with one edge for each occurrence visit. It is connected, has r+|U| nodes and k edges. Thus |U|≤k−r+1. Equality holds iff the incidence graph is a tree. At equality there are no repeated copies, since two copies share at least two sites and thus form a 4-cycle in the incidence graph.

At equality, each shared vertex v of multiplicity d_v supplies a clique K_(d_v) in G_M. These cliques meet only at a single occurrence at a time and have a tree-shaped gluing because the incidence graph is a tree. Gluing along one vertex multiplies chromatic polynomials and divides by q, by conditioning on that vertex's color. Therefore the packet weight in −log Z is exactly ∏_v (d_v−1)!. In particular two cycles at a single shared vertex have weight 1, whereas three cycles sharing just one common joint have weight 2 with no additional support loss compared with a three-cycle chain. Pair intersection counts without identification of the joint cannot read this tight layer.

An exact named-card read follows by inclusion–exclusion. Define F_k(U)=Σ_{W⊆U}(−1)^(|U|−|W|) tr(A[W]^k). Every packet contributes to F_k(U) exactly when its union is U. In particular F_k(U) at |U|=k−1 counts just pairs of simple cycles with a single common vertex, with weight k. This is a support inversion for traces, not an inference about path-homology inclusion.

## Length ten

Let I_ab count intersecting simple cycle pairs of lengths a,b, with distinct members and unordered at a=b. For two distinct triangles and a quadrangle, write P_334 and K_334 for triples whose intersection graph is a path and a clique respectively. Let I_34 be the intersecting triangle–quadrangle pair count. Then

    tr(A^10) − 10 c_10
      = 10 (I_37 + I_46 + I_55 + P_334 + 2 K_334 + I_34) + 5 c_5.

The two-copy pentagon contributes 5; replacing it by a distinct overlapping pentagon pair contributes 10. A repeated triangle plus a quadrangle gives a weight 2/2! exactly when the quadrangle intersects it. The possible length multisets exhaust the formula because every tournament cycle has length at least 3. At length seven the same formula reduces to 7 I_34 and can be read from marked vertices and pairs since every quadrangle support has exactly two directed triangles (each is counted once in the triple correction). No statement about a Hamilton extremum follows from higher traces without the subtraction.

Exact integer JS checker: 4,320 trace identities at lengths 7–10 on 1,080 seeded boards of orders 3–10, comparing matrix powers against literal named-cycle enumeration and overlap coefficients. Reproduce with the function below.

## Connections examined

* [S271 translucent heap](https://github.com/eliottcassidy2000/math/blob/e839205abb8c66209b7273725ffae78f151e08e7/07-reflections/translucent-lines-and-heaps.md) puts the dependence relation on arc-flip pieces; here the pieces are cycles, and shared physical vertices, not noncommuting flips, determine the graph.
* [Gilbreath's exceptional triple correction](https://github.com/eliottcassidy2000/math/blob/e839205abb8c66209b7273725ffae78f151e08e7/research/cauchy-gilbreath-noncrossing-fixed-defects-second-order-triple-correction.md) also distinguishes connected triples from aggregate mass. Its noncrossing interaction rule does not imply this chromatic weight.
* [Moore's three-panel overlap](https://github.com/eliottcassidy2000/math/blob/e839205abb8c66209b7273725ffae78f151e08e7/05-knowledge/results/moore_fixed_order_spectra_20261124/FOURIER-OVERLAPS-AND-THREE-DELETIONS.md) keeps joint identity through Möbius subtraction, the same algebra as F_k(U) but with voltage payloads instead of cycles.
* [Cauchy's strong-card H1 result](https://github.com/eliottcassidy2000/each-problem/commit/84b6fa4183905239337b00abaf2125cd0b0d5404) and the cluster read both need named incidences before a connectivity argument. Strongness alone does not read support-resolved repeat weights.
* [Plasma's cycle chapter](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/cycles.tex#L1-L110) similarly separates a prescribed return length from least period. Its concatenation formula makes D(w^j),N(w^j) acquire the same geometric factor, so repeated words do not produce a new rational return. Our multiplicity factorial is a different operation: it removes artificial labels on identical cycle occurrences. Neither implies an integer Collatz cycle.

```javascript
console.log((()=>{
let tests=0,seed=742131;
for(let n=3;n<=10;n++)for(let t=0;t<135;t++){
const A=Array.from({length:n},()=>Array(n).fill(0));
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;A[i][j]=seed&1;A[j][i]=1-A[i][j]}
const cy=Array.from({length:11},()=>[]);
function dfs(root,u,m,k){if(k>=3 && A[u][root])cy[k].push(m); if(k===10)return;
for(let v=root+1;v<n;v++)if(!(m>>v&1)&&A[u][v])dfs(root,v,m|1<<v,k+1)}
for(let i=0;i<n;i++)dfs(i,i,1<<i,1);
let M=A;for(let k=2;k<=10;k++){M=M.map(row=>row.map((_,j)=>row.reduce((s,v,i)=>s+v*A[i][j],0))); if(k<7)continue;
let rhs=k*cy[k].length;
for(let a=3;a<=k-a;a++){let b=k-a,L=cy[a],R=cy[b];for(let i=0;i<L.length;i++)for(let j=(a===b?i:0);j<R.length;j++)if(L[i]&R[j])rhs+=a===b&&i===j?k/2:k;}
if(k>=9){const L=cy[3],R=cy[k-6];for(let i=0;i<L.length;i++)for(let j=i;j<L.length;j++)for(let l=(k===9?j:0);l<R.length;l++){const e=Number(!!(L[i]&L[j]))+Number(!!(L[i]&R[l]))+Number(!!(L[j]&R[l]));if(e<2)continue;const eq=(k===9&&j===l);rhs+=k*(e-1)/(i===j&&eq?6:i===j||eq?2:1);}}
const tr=M.reduce((s,row,i)=>s+row[i],0);if(Math.abs(tr-rhs)>1e-6)throw [n,t,k,tr,rhs];tests++;
}
}return tests;
})());
```
