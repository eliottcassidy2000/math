# Local Gilbreath seams classify a global row and column order, but only for one scan each

This extends the [exact local mixed-scan defect](https://github.com/eliottcassidy2000/abstract-structures/commit/d8c290f98c47bffd84e06b1daae6dbb08d4ec628). For a finite rectangular table of **pairwise distinct real entries**, the two abs-difference scans agree on every rectangle, allowing nonconsecutive rows and columns, if and only if permuting the rows and columns can make the entire table strictly increasing in both coordinates. The orders are uniquely determined by any reference column and row. This converts a potentially quartic family of tests into two sorts and one traverse. It does not convert third or later differences into a linear computation.

**Proof.** In a 2×2 rectangle with distinct entries, the local formula says the scans disagree exactly when the min and the max share a row or a column: that is the only case in which one of the two axis pairings pairs the min to the max. The equivalent sign test is that both horizontal comparisons point in the same direction and both vertical comparisons point in the same direction. To see necessity, if the extrema are diagonal then their relative positions give these comparisons directly. For sufficiency, if both horizontal comparisons agree and both vertical comparisons agree, reversing axes if needed makes the min top left and max bottom right.

Using all rectangles, any fixed pair of rows has the same relative order in every column, and any fixed pair of columns has the same relative order in every row. Sorting by a reference column and row therefore sorts the whole table. Conversely increasing entries along both axes make the extrema diagonal in every rectangle. Degenerate sizes with one row or one column reduce to sorting that one row or column. Distinctness is essential: a binary checkerboard has commuting scans but cannot be globally ordered on both axes.

**Two hostile tests.**
- Testing only adjacent cells does not suffice. In the table with rows (1,7), (8,9), (3,4), both adjacent squares commute. On the first and third rows the extrema lie in one row, so those scans disagree.
- Even all-rectangle commutation is not hereditary under one absolute scan. The strictly increasing table with rows (0,1,5) and (2,4,6) passes every initial rectangle. A horizontal scan leaves rows (1,4) and (2,2); two horizontal scans then a vertical scan give 3, whereas horizontal, vertical, horizontal gives 1. This is the smallest shape that can even hold that three-scan comparison.

**Transfer boundary.** The alternating signed differences of a matrix always commute. The theorem identifies precisely when all one-scan rectangle checks survive forgetting those signs in the distinct-height sector; the last example shows why consecutive staircase cuts must carry the *updated* comparison signs, not just the original row/column orders. The four-zero figurate chart is a special low-rank table, not evidence that prime-difference rows obey the global order condition. Compare the [shared-trajectory two-cut replay](https://github.com/eliottcassidy2000/math/commit/fa05e72f77940e9c32f26d7b5430aef9f711fe89) where replacing the literal earlier row with a separately feasible lower row changes the exact distance.

## Replay (Node.js)

```js
const dx=A=>A.map(r=>r.slice(1).map((v,j)=>Math.abs(v-r[j])));
const dy=A=>A.slice(1).map((r,i)=>r.map((v,j)=>Math.abs(v-A[i][j])));
const same=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const eq=A=>same(dx(dy(A)),dy(dx(A)));
function check(A){
 const n=A.length,m=A[0].length;
 let all=true,local=true;
 for(let i=0;i<n;i++)for(let j=0;j<m;j++)
  for(let k=i+1;k<n;k++)for(let l=j+1;l<m;l++){
   const t=eq([[A[i][j],A[i][l]],[A[k][j],A[k][l]]]);
   all=all&&t; if(k===i+1&&l===j+1)local=local&&t;
  }
 const I=Array.from({length:n},(_,i)=>i).sort((i,k)=>A[i][0]-A[k][0]);
 const J=Array.from({length:m},(_,j)=>j).sort((j,l)=>A[0][j]-A[0][l]);
 const B=I.map(i=>J.map(j=>A[i][j]));
 const sorted=B.every((r,i)=>r.every((v,j)=>(!i||B[i-1][j]<v)&&(!j||r[j-1]<v)));
 if(all!==sorted)throw Error("all-rectangle criterion");
 return {all,local};
}
let tested=0;
function permute(prefix,left,n,m){
 if(!left.length){check(Array.from({length:n},(_,i)=>prefix.slice(i*m,(i+1)*m)));tested++;return}
 for(let j=0;j<left.length;j++)permute(prefix.concat(left[j]),left.filter((_,k)=>k!==j),n,m);
}
for(const [n,m] of [[2,2],[2,3],[3,3]])permute([],Array.from({length:n*m},(_,i)=>i),n,m);
const M=[[0,1,5],[2,4,6]],N=[[1,7],[8,9],[3,4]];
if(!check(M).all||dy(dx(dx(M)))[0][0]!==3||dx(dy(dx(M)))[0][0]!==1)
 throw Error("third scan");
if(check(N).all||!check(N).local)throw Error("local versus all");

console.log({tested});
```
