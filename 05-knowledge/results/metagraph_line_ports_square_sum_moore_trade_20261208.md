# Lines and their endpoints: the 3–4–5 transfer and a degree-57 trade boundary

This follows the [projective line-cycle cap](projective_caps_elliptic_trefoil_20261208.md) and [Fermat compositeness test](fermat5_tournament_factor_and_affine_break_20261208.md). The distinction is between a marginal count and an arrangement that survives a physical rearrangement or a subsequent test.

## 1. The exact 12→16/17/18 square-sum handoff

Let Q_n join distinct positive labels at most n when their sum is a square. At 12 there are three path components, in the following actual order:
    2–7–9                    (3 vertices, 2 edges),
    12–4–5–11                (4 vertices, 3 edges),
    8–1–3–6–10               (5 vertices, 4 edges).
Keep these twelve labels, skip 13,14,15, and adjoin 16,17,18. Their contacts are exactly 16–9, 17–8, 18–7: all square sum 25. The ancestral components now have respectively **4,3,5 edges**, not 3,4,5 in the original order. The 3-origin is now branched at 7, the 4-origin receives nothing, and the 5-origin remains a path. The sorted 3,4,5 survives while the ancestry changes.

In the full prefixes, including 13–15, the graph is connected with one cycle at every height 15 through 18. The unique path at 15 is
    8,1,15,10,6,3,13,12,4,5,11,14,2,7,9.
Extending at 9 and at 8 gives the only paths up to reversal at 16 and 17. At 18 the new leaf attaches to **7 in the interior**, rather than an endpoint. There are now three forced leaves, so no Hamiltonian path. The same edge-minus-vertex count, same connectivity and same cycle rank miss the distinction. Compare the [earlier consecutive-endpoint handoff](moore_56_consecutive_and_fixed_switches_20261205/README.md).

## 2. A common arrangement test for projective lines and metagraph ports

For an incidence matrix M with lines in rows and points in columns, M M^T records *where* lines meet and M^T M *which* point pairs are covered. Row and column sums say neither. In a projective plane of order q, choose two lines and points u,v exclusive to the respective lines. Exchange u,v between these two rows. All point degrees and line sizes survive, and the two switched lines still meet in their original point. Nevertheless either Gram matrix has exactly **2(q−1) missing pairs and 2(q−1) double pairs**, counted as unordered off-diagonal entries. For the line Gram, each of the q−1 other lines through u but not v loses one intersection and gains another, and the same holds with u,v interchanged. Apply the dual argument for the point Gram. This is the exact cost of losing incidence under the marginally invisible swap.

The [size-five blue counterfeit](metagraph_colored_flow_cycle_packets_20261203/README.md) does the corresponding swap with metagraph lines: 4→6 and 22→13 become 4→13 and 22→6. The degree and open/closed color ledgers survive, as do closed packets, but the ordered free-score vector on one endpoint is no longer the negative of its partner's. For the actual ordered metagraph the attachment test is at the level of *named endpoint profiles* (and richer attachments require the endpoint path kernel). For a projective line system it is the two Gram matrices; for a Moore graph it is whether named pairwise routes collide. These are three incidence tests, not three definitions of the same graph.

## 3. What is exact at the Moore rungs

At degree two the Moore graphs of diameter D are the odd cycles C_(2D+1): choosing the diameter chooses an arbitrary odd period, not a finite field. Diameter two selects C5. [Hoffman and Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) give precisely the remaining possibilities 3,7,57; Petersen and Hoffman–Singleton exist, and 57 is unresolved. [Damerell](https://www.cambridge.org/core/journals/mathematical-proceedings-of-the-cambridge-philosophical-society/article/on-moore-graphs/7493026A705CB99FF75E46AE47FB06AA) rules out higher diameters for degree greater than two.

For any root of a degree-d diameter-two Moore graph, the d branches of leaf size q=d−1 give a pencil of d lines after adding infinity. Its point budget is exactly q²+q+1. The [checked local line construction](a002061_minimal_tournaments_20261203/MOORE.md) makes the sizes concrete:
    Petersen d=3:       7 points; 4 of the 4 required transverse lines locally possible.
    Hoffman–Singleton: 43 points; max 15 of the 36 required transverse lines locally possible.
    Degree 57:          3193 points; at most 400 of 3136 locally possible (conditional).
The 7 points are an actual Fano completion (two labelled choices for the local model); 43 is PG(2,6)'s *parameter count*, not a finite-field plane. In fact the Bruck–Ryser obstruction rules out any projective plane of order six. The graph with degree 7 exists anyway. For 57 the relevant pencil parameter is order **56**, not order seven or fourteen; those other plane orders arise in different probes. The local bound does not require or rule out arbitrary nonlocal lines. Also the [strong two-shore decoder](moore_tournament_products_5_10_50_20261130/README.md) yields exactly Petersen and Hoffman–Singleton in its restricted matching grammar, not a general degree-57 impossibility.

The familiar counting table loses its match coordinates. Write P_ij for the reciprocal matchings between leaves of distinct branches, and for each branch pair retain the matrix
    M_ij = P_ij + sum_(k distinct from i,j) P_ik P_kj.
The diameter-two completion condition is exactly M_ij=J_q for every pair. Each row and column has the right total q before any test, like the projective row/column ledger. What matters is that the *same ordered endpoints* do not collide. The [Wilson action calculation](moore57_quadratic_tensors_20261125/WILSON-ACTION-AND-RIGID-MOORE-CHARTS.md) has the same type of exact swap penalty: one matching transposition makes precisely two triangles and 2(d−3) squares. At 57 this is **2 triangles and 108 squares**, with all degrees and matchings still intact. More generally a rearrangement moving r endpoints in a single matching produces r triangles and r(d−3) squares. Each new edge closes its former unique two-step route. Its endpoints formerly had d−1 length-three routes by the full adjacency equation, of which two use a deleted incident matching edge through the head on the opposite side. No triangle or square can use two of the new matching edges, and the surviving old length-three routes are all in the leaf board. The global squared route-defect energy (sum over unordered branch pairs) therefore increases by (4d−6)r.

## 4. A new completion-to-completion boundary: no internal trade on nine branches

Fix a *finished* degree-57 chart, if one exists. Hold the rooted labels and all matchings fixed except those **inside** a chosen set I of at most nine branches. Then there is no different completed chart. This is a uniqueness statement for the conditional local completion, not a claim a first chart can be built.

Here is the proof, using the [old one-board leakage identity](moore57_branch_rank_and_binary_code_20261201/README.md) in a new two-board comparison. On the individually zero-sum fibres the leaf adjacency B obeys B²+B=56I. Let X be its I block and C the contact matrix from I to outside. Then
    C^T C = 56I−X²−X.
If a second chart changes X to X', subtracting the off-diagonal equation gives C(X'−X)=0. Set K=ker C; K is invariant for X and X', both have spectrum contained in {7,−8} on K, and the symmetric difference vanishes on K-perp. Its trace is zero because matching matrices never change diagonal branch blocks.

For at most eight branches, −8 is excluded since the leaf subgraph inside I is (|I|−1)-regular. For exactly nine it is 8-regular and must be connected: different connected components all meet each branch in a common component-specific slice size, by the matching bijections. A difference of component indicators with branch sums zero would otherwise be an 8-eigenvector, violating 56−8²−8≥0. If −8 occurred the connected induced graph would be bipartite, and its eigenvector would have values +1 and −1 (up to an overall scalar). Each outside leaf sees nine inside sites, so its nine signed contributions cannot sum to zero, contradicting C v=0. Thus X on K can only be 7I. Trace equality on K forces X' to have no −8 component there either. Hence X'=X.

There is also a rank boundary valid without limiting I. On the zero-sum fibres any two completed charts of the same degree differ by a scalar multiple of a difference of equal-rank orthogonal spectral projections, so the edit rank is even. Rank two forces a **mere relabeling**. In the full adjacency coordinates a symmetric hollow rank-two edit matrix has eigenvalues ±lambda; its two eigenvectors must have equal magnitudes at every coordinate. Grouping by their relative signs gives two sets with every cross entry nonzero, and no within-set entry. Since the entries are ±1 and row sums vanish, each set has equally many positive and negative factors. Each of the two old lost-edge blocks is therefore complete bipartite; absence of a square forces one set to have size two. Call its vertices u,w. For any column v changed in the other set, the edit there is supported on u,w with opposite signs. The outside equation A_(outside,S) Delta_S=0 says that u,w agree at every exterior vertex. Inside S their incident old edges are exactly those swapped by the edit. Hence the two charts differ by the label transposition (u w). In a fixed-root chart this transposition must swap two leaves of the same branch, and changes its matching to every other branch. Consequently any genuinely new fixed-root chart requires edit rank at least four; any nonempty physical trade in a proper subset of at most nine branches is impossible even when many endpoint swaps are allowed at once.

## Finite replay (JavaScript)

```js
const check=x=>{if(!x)throw Error("failed")};
function edges(V){
  return V.flatMap((a,i)=>V.slice(i+1).filter(b=>Number.isInteger(Math.sqrt(a+b))).map(b=>[a,b]));
}
const range=n=>Array.from({length:n},(_,i)=>i+1);
function components(V){
  let E=edges(V),seen=new Set(),out=[];
  for(let v of V)if(!seen.has(v)){
    let X=[v];seen.add(v);for(let u of X)for(let [a,b] of E)if(a===u||b===u){
      let w=a===u?b:a;if(!seen.has(w)){seen.add(w);X.push(w);}
    }
    out.push([X.length,E.filter(([a,b])=>X.includes(a)&&X.includes(b)).length]);
  }return out.sort((a,b)=>a[0]-b[0]);
}
check(components(range(12)).join(";")==="3,2;4,3;5,4");
let hole=[...range(12),16,17,18];
check(components(hole).join(";")==="4,3;5,4;6,5");
for(let n=15;n<=18;n++){
  let V=range(n),E=edges(V);
  check(components(V).join()===n+","+n);
  let N=v=>E.flatMap(([a,b])=>a===v?[b]:b===v?[a]:[]);
  let L=V.filter(v=>N(v).length===1);
  check(L.join()==={15:"8,9",16:"8,16",17:"16,17",18:"16,17,18"}[n]);
  if(n===18)continue;
  let path=[8,1,15,10,6,3,13,12,4,5,11,14,2,7,9];
  if(n>=16)path.push(16);if(n>=17)path.unshift(17);
  check(path.length===n&&new Set(path).size===n&&path.slice(1).every((v,i)=>N(path[i]).includes(v)));
}
let L=[],seen=new Set();
for(let a=1;a<8;a++)for(let b=a+1;b<8;b++){
  let l=[a,b,a^b].sort((x,y)=>x-y);if(!seen.has(l.join())){seen.add(l.join());L.push(l);}
}
let a=L[0].find(x=>!L[1].includes(x)),b=L[1].find(x=>!L[0].includes(x));
L[0]=L[0].map(x=>x===a?b:x);L[1]=L[1].map(x=>x===b?a:x);
let hist=(V)=>{let Z=Array(4).fill(0);for(let i=0;i<V.length;i++)for(let j=i+1;j<V.length;j++)Z[V[i].filter(x=>V[j].includes(x)).length]++;return Z;};
check(hist(L).join()==="2,17,2,0");
check(hist(range(7).map(x=>L.flatMap((l,i)=>l.includes(x)?[i]:[]))).join()==="2,17,2,0");
```
