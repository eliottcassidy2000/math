# Three-phase synthetic Gilbreath wall: optimal raw-cell fault deadline

After the binary transient in the width-three wall model, compare a fixed lag (L>0) with (3\nmid L). The two low wall values are distinct. In contrast to the [wrong-comparison model](https://github.com/eliottcassidy2000/math/blob/c75fb50e66cf3a9fd6c1bf3a588d519c12c39331/research/weil-gilbreath-wall-robust-return-at-dyadic-primary-length.md), allow one **raw wall cell** to be wrong: every comparison incident to that time uses the same wrong value.

The optimal fixed bank still needs **five comparisons**, but its earliest possible last raw read, if offsets start at zero, is exactly

    max(8,L+4).
It attains both optima simultaneously. Overlap changes the fault model, but a short, carefully placed overlap can preserve protection.

## Raw cells as vertices, comparisons as edges

Place an edge ((i,i+L)) for each comparison queried. It creates a forest of paths (edges move forward by the same positive lag and each time has at most one predecessor and one successor). A raw error at a vertex flips the incidence star of its edge positions. Two uncorrupted edge transcripts can be confused under one raw error per hypothesis precisely when their difference is a sum of at most two such stars.

At width three after the transient, return corresponds to a constant wall word. A nonreturn word differs from one of the constant choices on exactly one of the three time residues; all three alternatives occur among the nonzero recurrent masks. For a chosen residue, mark precisely its vertices. The resulting edge difference is its cut. In each path component with (N) vertices and (j) marks, the only two vertex sets with that cut are the marked set and its complement. Thus the minimum number of raw errors that can realize the difference is (sum\min(j,N-j)), summed over components. Protection against one raw error means this cost is at least three for each residue.

If any residue has fewer than three read vertices, that cost is at most two. Hence the bank needs at least nine distinct raw cells, giving at least five comparisons and final offset at least eight. Five distinct starting times also require the last endpoint to be at least (L+4).

## Exact earliest banks

| Lag | Comparison starts | Latest endpoint |
|---|---|---:|
| 1 | 0,1,3,5,7 | 8 |
| 2 | 0,1,2,5,6 | 8 |
| 4 | 0,1,2,3,4 | 8 |
| ≥5, not divisible by 3 | 0,1,2,3,4 | L+4 |

For lags 1, 2 and 4, the graph covers all nine times and has components of size two or three. Two adjacent sites in a component have different residues; a three-site component has all three residues. Thus no residue exceeds half of any component and its cost equals its three read vertices. For lags at least five the five edges are disjoint and the two endpoint blocks each contain each residue once and two residues twice. Their singleton residues differ since (3\nmid L), so every residue occurs at least three times. These give the simultaneous optimum.

An exhaustive small replay looks for banks at the theoretical deadline and computes the two-star obstruction directly. The proof above covers every allowed lag. This is an already-binary synthetic periodic tail, not a statement about raw prime gaps.

~~~js
console.log((function(){
function find(L){
 const m=Math.max(5,9-L),H=m+L-1;
 for(let mask=0;mask<1<<m;mask++){
  let choose=[];for(let i=0;i<m;i++)if(mask>>i&1)choose.push(i);
  if(choose.length!==5)continue;
  const stars=Array(H+1).fill(0);let t=[0,0,0];
  choose.forEach((i,j)=>{stars[i]|=1<<j;stars[i+L]|=1<<j;for(let a=0;a<3;a++)if((i%3===a)!==((i+L)%3===a))t[a]|=1<<j;});
  const d=new Set();for(const x of stars)for(const y of stars)d.add(x^y);
  if(t.every(x=>!d.has(x)))return [L,H,choose];
 }
 return [L,H,null];
}
return [1,2,4,5,7].map(find);
})());
~~~
