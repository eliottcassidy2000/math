# Covariance bank distance is a two-level test in every arity

The [binary four-cycle distance law](https://github.com/eliottcassidy2000/math/blob/8865b596064e1581d7d4295f44d01ef4bfb1fadb/research/tree-covariance-four-cycle-bank-and-fault-thresholds.md) extends to every fixed d≥2, but for d=3 a cycle by itself is not enough. The complete finite test uses the disagreement supports of two partitions of **d² named leaves** into d unnamed blocks of d. We still use exact LCA-depth queries (or calibrated exact covariances as in [Euler's recovery](https://github.com/eliottcassidy2000/math/blob/58dd513b16b4be4223ee94f01de539bd8c4c04e0/research/euler-marked-tree-broadcast-census-and-lca-crosswalk.md)), not noisy empirical correlations.

**Theorem.** On N=d^n leaves with n≥2, let B be any fixed pair bank. Its minimum Hamming distance across distinct complete hierarchies is the minimum, over all d²-leaf subsets S and distinct equal-size partitions P,Q of S as above, of the number of B pairs that lie in the same block in exactly one of P,Q.

For the upper bound place S in an otherwise unchanged depth-two subtree; P,Q are its two choices of sibling blocks. Their full disagreement is exactly the described set. For the lower bound take the first common node block where the hierarchies split it differently. In the overlap of their two child partitions put one bipartite multigraph edge per leaf, between its two child labels. This multigraph is regular of degree b=d^j and splits into b perfect matchings by Hall's theorem (remove one matching at a time). If b=1 the partitions are identical. Otherwise b≥d, and at least two of the matchings differ as permutations; if all matchings used the same permutation the two child partitions would again agree. Select d matchings including two distinct ones. Their d² named leaves form distinct partitions of the required kind. Every disagreement pair on this small selection lies together below the marked parent in one hierarchy and splits at the parent in the other, irrespective of the remaining lower levels. Hence the B-distance of the full hierarchies is at least the claimed finite minimum. This avoids assuming that any short cycle in the overlap can be realized on its own.

## Ternary omission graphs and the full-register ceiling

The local types of a pair of ternary splits are the 3×3 matrices with margins 3, up to row/column permutation and transpose. Besides equality there are exactly the following four types. A matrix entry M_ij stores that many labeled vertices at cell (i,j), and the discrepancy graph connects distinct vertices sharing exactly one of row/column.
```
matrix rows      changed pairs
003 / 120 / 210       8
012 / 120 / 201      12
012 / 111 / 210      14
111 / 111 / 111      18
```
The last graph contains the 12-edge graph: use its three diagonal cells as the three degree-four vertices and the other six as degree-two connectors (keep only the edges from each offdiagonal cell to the two diagonal cells it meets). Thus a noiseless bank recovers precisely when its omission graph contains **none of the first three graphs** as subgraphs (not necessarily induced). The first is K_{2,4} plus isolated vertices, and the second is the alternating six-cycle with one side of its vertices doubled. The 14-edge graph must also be tested; merely disallowing K_{2,4} is insufficient. The following short enumeration verifies the list of matrices without sampling:
```js
const ps=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]],rows=[],canon=new Set();
for(let a=0;a<=3;a++)for(let b=0;a+b<=3;b++)rows.push([a,b,3-a-b]);
for(const a of rows)for(const b of rows){
 const c=a.map((x,i)=>3-x-b[i]);if(c.some(x=>x<0))continue;
 const M=[a,b,c];let k="999999999";
 for(const I of ps)for(const J of ps)for(const t of [0,1]){
  const s=I.flatMap(i=>J.map(j=>t?M[j][i]:M[i][j])).join("");
  if(s<k)k=s;
 }
 canon.add(k);
}
if([...canon].sort().join()!=="003030300,003120210,012111210,012120201,111111111")throw Error("types");
```

In every arity the full read matrix has minimum distance **4(d−1)**. Within a local split at least two rows of the overlap split their mass (one split row alone cannot balance every column). Each split loses at least d−1 old within-block pairs, with equality for cell sizes d−1 and 1. By equal total within-block pair counts the number gained equals the number lost, giving the bound. Swapping one element between two sibling blocks attains it. Therefore even full reads tolerate a combined budget of exactly 2e+s≤4d−5, for e wrong reports and s erasures. In the ternary case this allows three wrong reports but not four. For restricted banks use the weighted local test, not this full-register ceiling.

This is an exact gluing counterpart to the [Petersen routing of three marked ports](https://github.com/eliottcassidy2000/math/blob/main/research/cauchy-parity-solids-tournament-cube-petersen-routing.md): retaining all labels on a local collar gives a transport statement; retaining just a coarse cycle does not. It also extends the [Gilbreath small-support fault ceiling](https://github.com/eliottcassidy2000/math/blob/050f71b7d9746859b91a6afceba99d11aecdfd18/research/gilbreath-frontier-four-error-adaptive-fourteen.md) in an independently defined deterministic register.
