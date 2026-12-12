# Two missing lines and a missing quartet: sharp three-row budget

Continue [one-line plus report loss](kaczynski_odd_cross_cut_sharp_line_and_report_loss_20261212.md), but now the adversary removes **both** one row and one column, then erases one further legal comparison. Work with one opposite observer and fixed, distinct quartet reads. As before, a query is an edge on the rook graph, and robust relative recovery means that the surviving graph is connected and bridgeless.

**Theorem.** On an m-by-n board with m,n>=3, there is an explicit bank of
\[
m\bigl(n+3+\lceil(n-3)/2\rceil\bigr)
\]
comparisons, or its transpose if cheaper. On every 3-by-n board the stated construction is optimal: the exact budget is (9n+9)/2 for odd n and (9n+12)/2 for even n. In particular the added physical fault changes the optimal count, but does not force the degree-four toroidal budget of 2mn.

## Three spine columns

Choose three spine columns. In cyclic column order arrange them as S X S Y S, with X and Y consecutive blocks of nonspine columns satisfying |X|=floor((n-3)/2) and |Y|=ceil((n-3)/2). Put a horizontal cycle in every row. Pair the columns of X with the first |X| columns of Y, adding each paired comparison in every row. Such pairs are not adjacent on the row cycle. If a column of Y is left over, in every row join it to a nonadjacent spine column (among three spines, at most two are adjacent). Finally put a vertical cycle on the rows at each of the three spines, and no vertical comparisons elsewhere. The total is mn+3m+m*ceil((n-3)/2).

After deleting one row, each vertical cycle becomes a spanning path on the remaining rows. After deleting one column, each horizontal cycle becomes a spanning path on its surviving columns, and at least two vertical spines remain. Losing a vertical comparison leaves at least one complete vertical spine, so all row paths connect. Losing a chord does not affect the paths at all.

If a horizontal path edge is erased, the other rows remain connected together through the surviving spines. The split row has two fragments; any fragment containing a spine has a vertical path into the other rows. A fragment without a spine is a consecutive part of X or of Y. Each of its cells has a chord to a cell outside its block, and these chord endpoints are distinct within the block (the extra chord for the unpaired cell goes to a spine instead of the other block). A fragment of length at least two therefore retains a chord after one column is deleted. If it is a singleton, that cell must be a path endpoint, so the missing column is adjacent to it on the original cycle; its nonadjacent chord cannot have disappeared. The other fragment contains a surviving spine in either case. This proves robustness.

## Sharp lower bound for three rows

On every board each cell needs at least three incident edges. Otherwise delete a line covering a neighbor without deleting the cell, choose the other missing line to avoid the cell, and erase any last incident edge. Any **mixed cell**, with both a vertical and a horizontal edge, needs at least four: take for the two lost lines the row of one vertical neighbor and the column of one horizontal neighbor. At most one incident edge survives if its original degree was at most three.

Now take m=3. After the third row disappears, the other two rows must have vertical rungs in at least three columns, since a column loss and a report loss could eliminate two rungs. This applies to every pair of rows. Thus each row has at least three vertically incident cells. They are all mixed, since there are at most two vertical neighbors and every cell needs degree at least three. The degree sum within each row is at least 3n+3.

When n is even, the row sum is at least 3n+4: if at least four cells are mixed this is immediate. If there are exactly three vertically incident cells, all three must connect to both other rows to provide each of the two required sets of three rungs. The vertical degree part of this row sum is then 6, and the horizontal part is even since each horizontal edge contributes twice to the row sum. Thus the odd lower bound 3n+3 rounds up. Summing the three row degree sums proves both sharp values without inferring connectivity from degree alone.

## Verification

The replay below checks every row-column deletion, followed by the equivalent bridgelessness test. Across m,n=3..20 there are 10,599,687 subsequent edge deletion cases represented by the checks.

```js

function spine(m,n){
 const E=[];const L=Math.floor((n-3)/2);const P=[0,L+1,n-1];
 for(let i=0;i<m;i++){
  for(let j=0;j<n;j++)E.push([i*n+j,i*n+(j+1)%n]);
  for(let j=0;j<L;j++)E.push([i*n+1+j,i*n+L+2+j]);
  if(n%2===0){const x=n-2,y=P.find(p=>Math.min(Math.abs(p-x),n-Math.abs(p-x))>1);E.push([i*n+x,i*n+y]);}
  for(const j of P)E.push([i*n+j,((i+1)%m)*n+j]);
 }
 return E;
}
function both(m,n,E){
 let hits=0;
 for(let a=0;a<m;a++)for(let b=0;b<n;b++){
 const active=x=>(x/n|0)!==a&&x%n!==b;const S=Array.from({length:m*n},()=>[]);E.forEach(([x,y],i)=>{if(active(x)&&active(y)){S[x].push([y,i]);S[y].push([x,i]);hits++}});
 const seen=[],low=[];let time=0,bridge=false;
 const dfs=(v,p)=>{seen[v]=low[v]=++time;for(const [w,id] of S[v])if(id!==p){if(!seen[w]){dfs(w,id);if(low[w]>seen[v])bridge=true;low[v]=Math.min(low[v],low[w])}else low[v]=Math.min(low[v],seen[w]);}};
 dfs(S.findIndex((_,i)=>active(i)),-1);if(time!==(m-1)*(n-1)||bridge)throw Error([m,n,a,b]);
 }
 return hits;
}
let cnt=0;
for(let m=3;m<=20;m++)for(let n=3;n<=20;n++){
 const E=spine(m,n);if(E.length!==m*(n+3+Math.ceil((n-3)/2)))throw Error("count");
 cnt+=both(m,n,E);
}
console.log(cnt);

```
