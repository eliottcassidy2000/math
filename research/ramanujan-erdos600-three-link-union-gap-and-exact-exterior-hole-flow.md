# Exact outside-hole reserves and a three-link gap in the cap-two page model

This advances the page-local necessary conditions after the [exact two-link flow](https://github.com/eliottcassidy2000/math/blob/607feff98ab61e9542f08d4437f2ce682541cedf/research/erdos600-schlafli-exact-two-link-reuse-flow.md) and [minimum hole reserves](https://github.com/eliottcassidy2000/math/blob/0e1d4306de2faa1b71a9786e689ea740b9d518d1/research/erdos600-order62-size30-14-18-minimum-hole-reserve.md). Neither the residual 16×16 page nor Erdős #600 is settled here.

## An exact reserve using partially covered rows and columns

For a fixed union U of link rectangles, let O be its complement in the board. Suppose row i needs at least L_i holes and column j needs at least M_j. Fill all U cells with holes provisionally, an optimistic choice when lower-bounding the number needed outside U. Then the residual requirements are r_i=max(0,L_i−|U∩row i|), and c_j=max(0,M_j−|U∩col j|). Let ν be the maximum number of outside cells selected with row counts at most r_i and column counts at most c_j; one bipartite flow computes ν.

The exact minimum reserve implied by the floors alone is
```
R_out = sum_i r_i + sum_j c_j − ν.
```
For necessity, in any admissible exterior selection mark r_i chosen cells per row and c_j chosen cells per column. The doubly marked cells form a feasible matching for ν. For sufficiency start with an integral maximum flow. An unsatisfied row and unsatisfied column share no unused exterior cell, since adding it would increase the flow. Fill each residual row and column quota with eligible unused cells; these newly selected row and column sets cannot conflict. Each vertex has enough exterior cells because the original floor is at most board width or height. Filling the interior only weakens the real constraints, so this is a valid, potentially stronger reserve in a full page.

The earlier reserve uses only wholly omitted rows and columns. For example on 14×18, use rectangles on rows 1…9 and columns 1…5, and rows 3…14 and columns 6…18. Every row and column belongs to the union's projection, so the old outside bound is zero. But rows 1 and 2 have only five interior cells, so at floors (6,5) the exact minimum reserve is two. The replay checks every exterior mask and every uniform floor pair on 3×3.

## Three links cannot always attain any pairwise price

On a 3×m board, m≥3, take three completely occupied 2×(m−1) link rectangles with each occupied cell allowed in at most two. For m>3 their column supports have a common column, so their omitted rows must be all distinct. For m=3 either their omitted rows or their omitted columns must be all distinct; use symmetry if needed.

With distinct omitted rows, any pair shares one row. Their shared column count is m−2, plus one if the omitted columns agree. Thus the total reuse is 3(m−2)+q, where q is the number of equal pairs among the three omitted columns. Necessarily q is **0, 1 or 3**, not 2. The three possible union sizes are exactly 3m, 3m−1 and 3m−3, attained by choosing respectively all distinct, exactly two equal or all equal omitted columns. In particular a board with 3m−2 occupied cells cannot be covered by these three links. Exact two-link minima are all m−2 on this board size, and the simple aggregate capacity and repeat-budget inequalities allow 3m−2. Even without demanding whole-board coverage, those three links must spend at least 3m−3 repeats, one more than the cardinality lower bound 3m−4. This example embeds in a larger chart if the named supports are confined to these rows and columns.

The underlying coherence issue resembles [the old six-fiber twin omissions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/six-fiber-crown-twin-hole-pairs.md) and [wheel transversals](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pair-graphs-versus-transversal-compatibility.md): pairwise exact summaries can forget whether equalities of the named supports compose.

## General cheap three-link prefilter

Assign each row and column its subset of incident links. For every nonempty subset S of {1,2,3}, compute A_S, the number of cells whose exact rectangle-membership set is S. Let e_i be the link edge totals and z_ij the exact pair reuse variables. Every cell in A_123 is a hole. In A_ij there must be exactly z_ij edges, and in A_i exactly e_i−sum_(j≠i)z_ij. Nonnegativity and the corresponding capacity bounds, plus the global edge and hole budgets including A_empty, are **necessary and sufficient for coloring the fixed membership bins** if per-link row and column degrees are ignored. Enumerate row and column membership histograms from ambient sizes and proposed one-, two- and three-way support intersections. Apply this cheaper test before any degree extension. The outside-hole flow can strengthen the budget by charging actual row and column floors outside the union. The remaining degree-constrained three-link assembly is not implied by this test.

```js
function reserve(a,b,O,L,M){
 const r=Array.from({length:a},(_,i)=>Math.max(0,L-b+O[i].reduce((s,x)=>s+x,0)));
 const c=Array.from({length:b},(_,j)=>Math.max(0,M-a+O.reduce((s,row)=>s+row[j],0)));
 const n=a+b+2,S=0,T=n-1,cap=Array.from({length:n},()=>new Int32Array(n));
 for(let i=0;i<a;i++){cap[S][1+i]=r[i];for(let j=0;j<b;j++)cap[1+i][1+a+j]=O[i][j];}
 for(let j=0;j<b;j++)cap[1+a+j][T]=c[j];
 let nu=0;
 for(;;){
  const q=[S],prev=new Int32Array(n).fill(-1);prev[S]=S;
  for(let t=0;t<q.length&&prev[T]<0;t++)for(let j=0;j<n;j++)if(cap[q[t]][j]>0&&prev[j]<0){prev[j]=q[t];q.push(j);}
  if(prev[T]<0)break;
  for(let j=T;j!==S;j=prev[j]){cap[prev[j]][j]--;cap[j][prev[j]]++;}
  nu++;
 }
 return [...r,...c].reduce((s,x)=>s+x,0)-nu;
}
const pc=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
const masks=[7,56,448,73,146,292];
for(let L=0;L<=3;L++)for(let M=0;M<=3;M++){
 const F=Array.from({length:512},(_,i)=>i).filter(x=>masks.every((m,i)=>pc(x&m)>=(i<3?L:M)));
 for(let O=0;O<512;O++){
  const grid=Array.from({length:3},(_,i)=>Array.from({length:3},(_,j)=>O>>(i*3+j)&1));
  if(reserve(3,3,grid,L,M)!==Math.min(...F.map(x=>pc(x&O))))throw Error([L,M,O]);
 }
}
const grid=Array.from({length:14},(_,i)=>Array.from({length:18},(_,j)=>+(!(i<9&&j<5)&&!(i>=2&&j>=5))));
if(reserve(14,18,grid,6,5)!==2)throw Error("partial row");

```
