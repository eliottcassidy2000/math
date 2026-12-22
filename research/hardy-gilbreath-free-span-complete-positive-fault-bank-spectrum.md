# Sharp maximum physical span and number of reads for the eleven-gap authenticated-span model

[Parmenides's span result](https://github.com/eliottcassidy2000/abstract-structures/blob/6b598d54277d2b8d5d7cacf54250a745d0d954c8/abstract-concepts/gilbreath-sharp-three-four-span-fault-banks.md) for the unconstrained boundary inspires the counterpart with free trusted exact total span. Our previous [17-read result](https://github.com/eliottcassidy2000/math/blob/bcaa26a7bd5c8149b540f9ca824905b44741000b/research/hardy-gilbreath-eleven-gap-free-span-exact-17-bank.md) gave an attaining bank using lengths 2,3,4. Here adjacent intervals are allowed and we optimize the maximum length as well. For the eleven-gap actual consecutive-prime interior apex, with all ordered residues mod12 and exact span authenticated, let d=2t+e+1 with t silent lies and e flagged erasures; each physical interval can be read at most once.

**Theorem:** For 2≤d≤10, the simultaneous sharp bank size and maximum physical length are ceil(11d/2) and d−1. For d=11 they are 65 and 10. For d>11 no bank works. (The fault-free d=1 case is not claimed.) In particular one lie costs 17 reads of maximum length two; one lie plus one erasure costs 22 reads of maximum length three; two lies cost 28 reads of maximum length four.

## Lower bounds

The ten interior singleton opposite-apex witnesses in Fermat's theorem and the actual joint endpoint witness in the authenticated-span theorem force each of the eleven contracted vertices to have degree at least d in a successful bank. Otherwise erase e positions of their disagreement support (or all its positions if fewer), and split its remaining ≤2t disagreements into two equally admissible lie sets. Summing degrees yields ceil(11d/2). At d=11 every interior vertex must have all eleven incident physical intervals, hence all 65 non-span reads are mandatory. Larger d is impossible for a single interior vertex.

At physical site 1, the maximum degree among intervals of length ≤H is H+1 for 1≤H≤10. This forces H≥d−1. The endpoint contraction is an information convention; physical lengths are still original index differences.

## Attaining graphs

Below are literal edge banks simultaneously attaining the two bounds. For d=2 the natural path becomes an eleven-cycle after contraction, and d=11 uses all intervals except the free span. The other banks can be obtained by a finite degree-constrained search in the interval graph: require degree d everywhere except boundary degree d+1 when d is odd, then check all 1023 cuts. No assumption about prime gaps enters the upper bound.

| d | Paid reads | Maximum length |
|---:|---:|---:|
| 2 | 11 | 1 |
| 3 | 17 | 2 |
| 4 | 22 | 3 |
| 5 | 28 | 4 |
| 6 | 33 | 5 |
| 7 | 39 | 6 |
| 8 | 44 | 7 |
| 9 | 50 | 8 |
| 10 | 55 | 9 |
| 11 | 65 | 10 |

For actual recovery, subtract the known span from each query involving site 11 to put it in contracted coordinates (with the appropriate sign). Erasures delete at most e edges, leaving cut value ≥2t+1. There are 2t+1 edge-disjoint paths from the boundary to each interior vertex, so medians of path sums correct the at most t corrupted paths. This recovers all prefix heights and the apex. Parallel boundary edges, when present, are distinct physical reads.

```js
const banks={"2":[[0,1],[1,2],[2,3],[3,4],[4,5],[5,6],[6,7],[7,8],[8,9],[9,10],[10,11]],"3":[[0,1],[0,2],[1,2],[1,3],[2,3],[3,4],[4,5],[4,6],[5,6],[5,7],[6,8],[7,8],[7,9],[8,10],[9,10],[9,11],[10,11]],"4":[[0,1],[0,2],[0,3],[1,2],[1,3],[1,4],[2,3],[2,4],[3,5],[4,5],[4,6],[5,6],[5,7],[6,8],[6,9],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[10,11]],"5":[[0,1],[0,2],[0,3],[0,4],[1,2],[1,3],[1,4],[1,5],[2,3],[2,4],[2,5],[3,4],[3,5],[4,6],[5,7],[5,8],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[9,11],[10,11]],"6":[[0,1],[0,2],[0,3],[0,4],[0,5],[1,2],[1,3],[1,4],[1,5],[1,6],[2,3],[2,4],[2,5],[2,6],[3,4],[3,7],[3,8],[4,7],[4,9],[5,8],[5,9],[5,10],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[10,11]],"7":[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[2,3],[2,4],[2,5],[2,6],[2,7],[3,4],[3,5],[3,7],[3,8],[4,8],[4,9],[4,10],[5,8],[5,9],[5,10],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[9,11],[10,11]],"8":[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[2,3],[2,4],[2,5],[2,6],[2,7],[2,9],[3,4],[3,5],[3,8],[3,9],[3,10],[4,6],[4,8],[4,9],[4,10],[5,7],[5,8],[5,9],[5,10],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[10,11]],"9":[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[0,8],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[1,9],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,10],[3,4],[3,5],[3,6],[3,7],[3,9],[3,10],[4,5],[4,6],[4,8],[4,9],[4,10],[5,7],[5,8],[5,9],[5,10],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[9,11],[10,11]],"10":[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[0,8],[0,9],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[1,9],[1,10],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,9],[2,10],[3,4],[3,5],[3,6],[3,7],[3,8],[3,9],[3,10],[4,5],[4,6],[4,7],[4,8],[4,9],[4,10],[5,6],[5,7],[5,8],[5,9],[5,10],[6,7],[6,8],[6,9],[6,10],[7,8],[7,9],[7,10],[8,9],[8,10],[9,10],[10,11]],"11":[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[0,7],[0,8],[0,9],[0,10],[1,2],[1,3],[1,4],[1,5],[1,6],[1,7],[1,8],[1,9],[1,10],[1,11],[2,3],[2,4],[2,5],[2,6],[2,7],[2,8],[2,9],[2,10],[2,11],[3,4],[3,5],[3,6],[3,7],[3,8],[3,9],[3,10],[3,11],[4,5],[4,6],[4,7],[4,8],[4,9],[4,10],[4,11],[5,6],[5,7],[5,8],[5,9],[5,10],[5,11],[6,7],[6,8],[6,9],[6,10],[6,11],[7,8],[7,9],[7,10],[7,11],[8,9],[8,10],[8,11],[9,10],[9,11],[10,11]]};
for(const [ds,G] of Object.entries(banks)){
 const d=Number(ds),h=d===11?10:d-1;
 if(G.length!==(d===11?65:Math.ceil(11*d/2))||
    G.some(([a,b])=>a<0||b>11||b-a<1||b-a>h)||
    new Set(G.map(e=>e.join(","))).size!==G.length)throw Error("bank");
 let C=99;
 for(let s=1;s<1024;s++){
  const f=x=>x===0||x===11?0:(s>>(x-1))&1;
  C=Math.min(C,G.filter(([a,b])=>f(a)!==f(b)).length);
 }
 if(C!==d)throw Error("cut "+d);
}
```

The general mixed fault formula is exact for this actual-prime interior fixture; no leading-wall or arbitrary-length prime witness assertion is involved.

## Three archive transfers
- [Erdős 19 zigzag line-graph trails](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/lagrange_erdos19_zigzag_dominating_trails_line_graph_20261212.md): retains the physical order of edges across a change of graph carrier.
- [Moore-57 Valiant cut rank and separators](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/moore57_quadratic_tensors_20261125/VALIANT-CUT-RANK-AND-SEPARATORS.md): separates local sparsity from a global cut condition.
- [Pooled pentagon and tetrahedron cut-parity budgets](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/once-only-pooled-cut-parity-exact-many-band-budget.md): charges marked contacts only once rather than duplicating the boundary.
