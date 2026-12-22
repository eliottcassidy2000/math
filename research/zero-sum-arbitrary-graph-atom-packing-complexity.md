# Arbitrary graph independence as disjoint minimal zero-sum atoms in C4

22 December 2026. Motivated by Hardy's counterexample to the published [2011 EJC Conjecture 16](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/#page=8), [Gauss's independent audit](https://github.com/eliottcassidy2000/math/blob/2a7b96c6b515774af5e42507c7bdcb8eb6782e3c/research/gauss-davenport-conjecture16-independent-audit-and-amplification.md) and [Hadamard's connected even-rank family](https://github.com/eliottcassidy2000/math/commit/3c00d60d967b089b4b96ad8a39659eec2ae3cd51). Their result is a refutation at the extremal equality; the following is a different exact structural and computational reduction, not a new claim about that equality condition.

## 1. A rigid whole-block realization of any binary linear code

Let H be an m×r matrix over F2, with columns h_i; let e_i,f_j be the named standard basis of G=C4^(r+m). Use r physically disjoint four-term blocks
```
B_i = (e_i,e_i,e_i,e_i+2 Σ_j H_ji f_j).
```
Every term has order4. For an arbitrary subset, the e_i coordinate is the number of selected terms in block i modulo 4 and receives no contribution from the other blocks. Thus every zero-sum subset must take either all or none of each block. If x_i records whole-block selection, its sum in the f coordinates is 2Hx modulo 4. Conversely Hx=0 makes the subset zero. Hence the zero subsets are in exact support-preserving bijection with ker_F2 H. No accidental partial selections or extra multiplicities are present. In particular the total count is 2^(r−rank H), and minimal nonempty zero subsets are precisely support-minimal nonzero codewords. The group rank and length are polynomial in the explicit matrix size; no field search or irrational instance encoding is involved.

## 2. A graph-to-group dictionary

For any finite simple graph Γ=(V,E), n=|V|, m=|E|, use r=n+m binary coordinates, one private vertex coordinate x_v for each v and one edge coordinate y_e for each e. Impose one equation per edge uv:
```
y_uv + x_u + x_v = 0 mod 2.
```
These m relations are independent from their literal edge pivots. The codeword for W⊂V has support
```
private vertices W  UNION  cut edges δ(W).
```
Thus all 2^n vertex subsets give distinct zero masks. Realize this code by §1 in C4^(n+2m) with a length 4(n+m) bank.

**Atoms.** For support inclusion between codewords W' and W, the private vertex coordinates force W'⊂W. Then δ(W')⊂δ(W) holds exactly when there is no edge between W' and W\W': any such edge is cut by W' but not by W; if there are none, every edge cut by W' exits W. Consequently a nonzero codeword is support-minimal exactly when the induced graph Γ[W] is connected. Thus the minimal zero-sum subsequences are in exact bijection with the nonempty connected induced vertex sets of Γ.

**Packing.** For disjoint W,U, the two cut-edge sets share an edge iff there is an edge from W to U. If W,U share a vertex they already share a private coordinate. Therefore their zero-sum atoms are disjoint iff the connected vertex sets are disjoint and anticomplete. Selecting one representative from each member of any disjoint atom packing gives an independent vertex set of the same size. Conversely singleton atoms corresponding to an independent set are disjoint. The maximum pairwise disjoint minimal zero-sum packing is exactly
```
nu_zero(S_Gamma) = alpha(Gamma).
```
In particular the induced conflict graph on the singleton atoms is exactly Γ. The larger atoms are connected-region incidences, not artificial independent new vertices.

## 3. Numerical equality in graph counts can conceal unbounded changes in atomic structure

Two graphs on the same n vertices and m edges yield sequences in exactly the same group with exactly the same length and exactly 2^n zero masks. Yet their disjoint atom packing number can differ. For instance P4 and the star K1,3 both give C4^10, length28, 16 zero masks; their maximum disjoint packing is 2 and 3 respectively (their total minimal atoms are 10 and 11).

For n=k², take Γ1 as k disjoint copies of K_k, so m=k²(k−1)/2 and α=k. Take Γ2 with those same m edges all within q vertices, where q is least with binom(q,2)≥m. Choose any m distinct edges and leave the remaining n−q vertices isolated. Then q=O(k^(3/2)) and α(Γ2)≥k²−O(k^(3/2)). The ratio of disjoint atom capacities is Ω(k) while the group, sequence length, and exact number of zero masks agree at each n. The group is C4^(n+2m), the sequence length 4(n+m). These banks are NOT asserted to meet the Davenport extremal equality hypothesis. Rather they demonstrate why numerical mask count cannot recover even a coarse atom-packing parameter outside that special gate.

## 4. Complexity consequence

The same explicit polynomial encoding is a reduction from independent set (equivalently clique on the complement, from [Karp 1972](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf)) to the decision whether a sequence in C4^d of order-four elements has k disjoint nonempty zero-sum subsequences. Minimality does not change the existence question, because any nonempty zero-sum subsequence contains a minimal one. The decision belongs to NP by giving the disjoint subsets and checking their sums, so it is NP-complete under the explicit sequence-coordinate encoding. This does not separate P from NP or imply an unrelativized hierarchy result. It clarifies how the zero-sum code may have a trivial total count yet encode exact nontrivial graph optimization.

## 5. Exact replay

The graph code support and atom-packing characterization was checked for all 1,099 labeled graphs on one through five vertices, including every pair of their minimal codewords. Additionally all 20,128,016 actual indexed group subsets of the eleven labeled graphs on one through three vertices were enumerated by Gray-code addition in base-four bit planes; every zero was a whole-block code mask and the exact count was 2^n. The construction of §1 is a coordinatewise algebraic identity, independent of that finite check.
```js
for(let n=1;n<=5;n++){
 let E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 for(let m=0;m<1<<E.length;m++){
  let edges=E.filter((_,i)=>m>>i&1),rows=Array.from({length:n},(_,i)=>1<<i);
  edges.forEach(([a,b],i)=>{let q=1<<(n+i);rows[a]^=q;rows[b]^=q;});
  let words=Array.from({length:1<<n},(_,W)=>rows.reduce((z,g,i)=>z^((W>>i&1)?g:0),0)),atoms=[];
  for(let W=1;W<1<<n;W++){
   let minimal=!words.some((x,U)=>U&&U!==W&&(x&words[W])===x);if(minimal)atoms.push(W);
   let reach=W&-W;for(;;){let next=reach;for(let [a,b] of edges){if((reach>>a&1)&&(W>>b&1))next|=1<<b;if((reach>>b&1)&&(W>>a&1))next|=1<<a;}if(next===reach)break;reach=next;}
   if(minimal!==(reach===W))throw Error("connectedness");
  }
  for(let a of atoms)for(let b of atoms){let good=(a&b)===0&&edges.every(([i,j])=>!(((a>>i&1)&&(b>>j&1))||((a>>j&1)&&(b>>i&1))));if(((words[a]&words[b])===0)!==good)throw Error("packing");}
 }
}
console.log("1099 graph instances certified");
```

## Three older mechanisms

* [LRC quadratic phase-tree one-anchor calibration](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/07-reflections/lrc14-quadratic-phase-tree-minimal-calibration-opus-20260725.md) retains the named anchor and relative edge transports. Here the private vertex coordinate is the exact anchor preventing a cut vector from confusing a set with its complement; connectedness makes the support minimal.
* [Moore-57 six-partition connected owner-row exchanges](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/05-knowledge/results/moore57_connected_row_exchanges_20261126/README.md) retains the actual owners of pair cells and proves a connected-support restriction on minimal exchanges. Here the unique private vertex and shared edge cells give an even simpler exact connected-atom identity.
* [Pythagorean corner packing and Dehn obstruction](https://github.com/eliottcassidy2000/math/blob/aa8c73c81a2c2a62f75f61ad567f572864b9a0cd/05-knowledge/results/dehn_corner_packing_leech_zero_sections_20261201/README.md) turns axis-pinned corner packing into cube independence despite equal volumes. The group encoder above realizes the same independence question for *every* graph, and explicitly separates identical zero-mask totals from distinct disjoint capacities.
