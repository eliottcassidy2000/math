# Complete multipartite universal banks for weighted circles

Use the [two-partition grid obstruction](https://github.com/eliottcassidy2000/math/blob/a2e461e9709a029192fcc86cc393ab4354968a00/research/littlewood-dark-circle-universal-fixed-bank-grid-obstruction.md): a pair bank is ambiguous exactly if its vertices can be placed in a row/column grid, with at most two labels per cell, each queried pair sharing a row or column, and neither partition constant.

The resulting classification for complete multipartite banks on n≥4 is exact:

- **Bipartite:** K_(a,b), with a≤b, is universal exactly when a≥3 and b≥5. In particular K_(3,4) fails and K_(3,5) works, although both are 3-connected.
- **Three or more parts:** it is universal exactly when at least three vertices lie outside its largest part. Thus on this family, the three-vertex-connectivity obstruction is the only one.

On three labels the complete triangle is universal; the general formula for three or more parts is stated only for n≥4.

## Bipartite threshold

If one shore contains two labels in diagonally opposed cells, each label of the other shore must lie in one of the two cross cells. Together they fit at most four labels. If b≥5, every pair of the smaller shore therefore shares a grid line, so that shore lies in one common row or column. A collection of pairwise aligned cells must lie in a common line: two distinct cells in the same row and different columns force any cell aligned to both into that row. With a≥3 the shore cannot fit in just one cell, so every label of the other shore is forced into the common line too. The grid is then trivial.

Conversely, for 3≤a≤b≤4 place the two shores on the two diagonals of a 2×2 grid, with capacity two in each cell. Every cross pair shares a line, and both partitions vary. If a≤2 put that shore in a single cell; split the larger shore between a different cell of its row and a different cell of its column, using additional cells if needed. This again gives a nontrivial grid.

## At least three parts

Assume at least three vertices lie outside any part. If two labels in the same part were diagonally opposed, all outside labels would again be restricted to their two cross cells. Both cells must be occupied since each holds at most two labels. But labels in opposite cross cells cannot be adjacent in the bank. Every label in either must therefore belong to the **same original graph part**, which is impossible: outside the original part there are at least two other parts.

Thus every pair within a part shares a grid line, and every pair across parts was queried and already shares a line. The entire collection is a single-line clique and the grid is trivial. In the other direction, when the largest part has just two labels outside (with at least three parts, these are two singleton parts), place those two exterior labels in one cell. Split the large part across that cell's row and column as above. This realizes a nontrivial grid and preserves the query between the two exterior labels.

The ambiguous grids can also be realized with positive locked clocks with identical singleton jets, using the [arbitrary energy-circle construction](https://github.com/eliottcassidy2000/math/blob/09f34ec25e12cea480f4e2021a23dd037342871e/research/hardy-dark-circle-generic-optimal-pair-jet-bank.md). The result neither optimizes the edge count over all graph families nor claims an adaptive worst-case budget.

## Replay

Checks all 86 complete multipartite sizes from n=3 through 9. For a fixed row partition, the crossing edges force column components; any other legal column partition could only merge those components, not fix an overfull intersection. This is the [one-partition replay](https://github.com/eliottcassidy2000/math/blob/5627427966b21cf03f62967cda1b7be8881b2a7f/research/tournament-clock-unrestricted-fixed-pair-banks-rook-test-seven-eight.md) specialized to the multipartite census.
```js
function obstruction(parts){
 const n=parts.reduce((s,x)=>s+x,0), lab=[],E=[];
 for(let i=0;i<parts.length;i++)for(let j=0;j<parts[i];j++)lab.push(i);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(lab[i]!==lab[j])E.push([i,j]);
 const rows=[0];
 function search(k){
  if(rows.length<n){
   for(let i=0;i<=k;i++){rows.push(i);const yes=search(Math.max(k,i+1));rows.pop();if(yes)return true;}
   return false;
  }
  if(k<2)return false;
  const P=Array.from({length:n},(_,i)=>i);
  function root(i){while(P[i]!==i)i=P[i];return i;}
  for(const [i,j] of E)if(rows[i]!==rows[j])P[root(i)]=root(j);
  if(P.filter((x,i)=>x===i).length<2)return false;
  const cells=new Uint8Array(k*n);
  for(let i=0;i<n;i++)if(++cells[rows[i]*n+root(i)]>2)return false;
  return true;
 }
 return search(1);
}
function* partitions(n,last=n){if(n===0){yield [];return;}for(let k=Math.min(n,last);k>0;k--)for(const a of partitions(n-k,k))yield [k,...a];}
let total=0;
for(let n=3;n<=9;n++)for(const p of partitions(n))if(p.length>=2){
 const yes=n===3?p.length===3:p.length===2?p[1]>=3&&p[0]>=5:n-p[0]>=3;
 if(obstruction(p)===yes)throw Error(p.join());
 total++;
}
console.log(total);
```
