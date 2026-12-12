# Exact whole-token loss budgets on a Frobenius parity grid

[Fermat's spatial observation theorem](fermat_frobenius_grid_marked_read_compression_20261212.md) decomposes the physical token code into nested tensor-product scalar codes. Consider a two-axis grid with m,n>=2, where the largest surviving scalar height has axis orders m−1 and n−1 on periods m,n that are p-powers. This occurs, for example, at twists zero and difference orders m−1,n−1. The largest scalar code is exactly the array code of zero row and column sums. For this family the following fixed, distinct whole-token budgets are sharp, for recovering the **entire** original phase:

| Allowed loss | Minimum reads |
|---|---:|
| None | (m−1)(n−1) |
| One flagged report erasure | (m−1)(n−1)+1 |
| Two flagged erasures, or one wrong token | mn−1 |
| Three flagged erasures | mn |
| Any one whole row or column, nothing else | mn−min(m,n) |
| Any one whole row or column, plus one flagged report | mn |
| One row and one column together, nothing else | mn |

Four flagged erasures or two wrong tokens cannot be handled by distinct reads even on the full board. Neither can simultaneous loss of a row and a column plus one additional report. This is not the rook setting where only the relative values of the surviving cells are requested.

## A cycle is the smallest possible invisible array

For any p-power M, the binomial evaluation columns binomial(z,i), 0<=i<M−1, sum to zero since their sum is binomial(M,i+1). They are independent, so the scalar code is single parity check. Tensoring gives the zero row/column sums. Smaller heights impose subcodes of the largest scalar code. Thus error and erasure thresholds for all whole tokens equal those of the largest scalar code: success there decodes each height, and a codeword in that one height witnesses failure if it cannot be decoded.

Regard cells as the edges of K_(m,n), and let F be the set initially unobserved. A codeword supported on a forest is zero, by peeling leaves. Every simple cycle supports a nonzero codeword with alternating signs (in characteristic two the signs coincide). More generally every nonzero codeword contains a cycle in its support. Hence the punctured distance is exactly the minimum number of observed edges on any simple cycle. In particular full determination holds exactly when F is a forest.

One extra erasure forces each component of F to be a complete bipartite graph, since any missing chord within a component would close a cycle when erased. A forest with that property is a star forest. At least two components are needed for m,n>=2, and two stars span the host (one center of each kind with disjoint leaves). Thus at most m+n−2 cells can remain unobserved. For two extra erasures, two different nontrivial star components create a 4-cycle with two observed edges, using one edge from each star. A single nontrivial star with at least two leaves likewise creates a 4-cycle with two observed edges, using an external vertex of the center's kind. Thus F has at most one edge, which works because all cycles have length at least four. With three erasures no initially absent edge is possible, because every edge lies on a 4-cycle. The unpunctured distance is four. One arbitrary wrong token needs punctured distance at least three, and two wrong tokens need five.

## Losing whole lines

If F contains two adjacent cells, deleting another line of the same kind as their shared endpoint closes a 4-cycle. Therefore resilience to one arbitrary line loss forces F to be a matching. Conversely a matching plus one row or column star has no cycles. A largest matching hides min(m,n) cells. For one line plus one further erasure, any initially hidden cell forms a 4-cycle with two cells of a different row and one extra erased cell. Hence all cells must be read, and a star plus one extra edge is acyclic. Losing one row and one column forms a spanning tree of K_(m,n); any other absent cell closes a cycle when those lines are chosen to avoid that cell. The full table follows. The same cycle criterion immediately makes one line plus one *wrong* token impossible with distinct reads, as the full board after a line loss has a 4-cycle with only two observed cells.

This is a finite phase-decoding result, not a theorem about actual prime gaps or the arithmetic geometry of Spec Z. The useful dictionary is that a missing observation is an edge of a bipartite graph, and its only obstruction is circulation around a cycle.

## Replay

All 70,480 observation masks on rectangles from 2×2 through 4×4 up to transpose; direct cycle-cost minimization checks the seven budgets.
```js
function pop(x){let t=0;for(;x;x&=x-1)t++;return t;}
let tested=0;
for(let m=2;m<=4;m++)for(let n=m;n<=4;n++){
 const N=m*n,L=(1<<N)-1,G=Array.from({length:m+n},()=>[]);
 for(let i=0;i<m;i++)for(let j=0;j<n;j++){const e=1<<(i*n+j);G[i].push([m+j,e]);G[m+j].push([i,e]);}
 const cs=new Set;
 for(let root=0;root<m;root++){
  function dfs(x,S,E,len){
   for(const [y,e] of G[x]){
    if(y===root){if(len>=3)cs.add(E|e);continue;}
    if(y>=root&&!(S>>y&1))dfs(y,S|(1<<y),E|e,len+1);
   }
  }
  dfs(root,1<<root,0,0);
 }
 const C=[...cs], loss=F=>{let z=4;for(const s of C){z=Math.min(z,pop(s&~F));if(!z)break;}return z;};
 const row=Array.from({length:m},(_,i)=>((1<<n)-1)<<(i*n));
 const col=Array.from({length:n},(_,j)=>Array.from({length:m},(_,i)=>1<<(i*n+j)).reduce((a,b)=>a|b));
 const minima=Array(7).fill(N+1), plan=[N-m-n+1,N-m-n+2,N-1,N,N-Math.min(m,n),N,N];
 for(let F=0;F<=L;F++){
  const live=N-pop(F),d=loss(F);
  for(let s=0;s<4;s++)if(d>s)minima[s]=Math.min(minima[s],live);
  if(live>minima[4]&&live>minima[5]&&live>minima[6]){tested++;continue;}
  const one=Math.min(...row.concat(col).map(T=>loss(F|T)));
  if(one>0)minima[4]=Math.min(minima[4],live);
  if(one>1)minima[5]=Math.min(minima[5],live);
  const both=Math.min(...row.flatMap(R=>col.map(C=>loss(F|R|C))));
  if(both>0)minima[6]=Math.min(minima[6],live);
  tested++;
 }
 if(String(minima)!==String(plan))throw Error([m,n,minima,plan]);
 console.log({m,n,cycles:C.length,minima});
}
console.log({tested});
```
