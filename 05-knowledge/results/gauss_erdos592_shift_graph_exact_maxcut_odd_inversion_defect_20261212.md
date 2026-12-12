# Exact MaxCut for the shift graph and Darby's forward-link cones

2026-12-12. Motivated by [Shannon's actual forward-link lift](https://github.com/eliottcassidy2000/math/commit/bed1d9c57103dde301a156f19f31629680329714) and [Littlewood's independent lift](https://github.com/eliottcassidy2000/math/commit/367ea0928ccd5a6ffec7c9fa9d3894c33741f28f). Write Sh(n) for the graph on pairs i<j with edges (i,j)–(j,k). For every n≥2,
```
MaxCut(Sh(n)) = ((n−2)/2) floor(n²/4).
```
The optimum is attained by cutting the ordered labels into two consecutive blocks of sizes floor(n/2) and ceil(n/2): give a pair bit one if it crosses the block boundary, zero otherwise. A triple contributes exactly when it is not wholly in either block.

## The tournament identity

A bit palette on pairs defines a tournament: for i<j orient i→j if the bit is zero, and j→i if it is one. Let d_i be the one-bit degree of label i and C the number of directed 3-cycles in this tournament. A shift edge is uncut exactly when its two consecutive bits agree. The three pair bits are then either all equal or exhibit a directed 3-cycle (the long pair differs). These cases are disjoint, so the uncut count is M+C, where M is the number of monochromatic bit triangles in the entire complete graph. In [Goodman's counting identity](https://www.tandfonline.com/doi/abs/10.1080/00029890.1959.11989408), a mixed triangle contributes exactly two wedges with differently colored sides. Thus the cut size is
```
(1/2) Σ_i d_i (n−1−d_i) − C.
```
For n=2m, maximize every product separately by d_i=m or m−1. The result is m²(m−1), as required, and equality forces C=0 and all degrees in those two values.

## The missing odd-order defect via sorting and an inversion bound

Let n=2m+1. The degree-wise bound alone would give (n/2)m², but this cannot be reached. We show
```
Σ_i (d_i−m)² + 2C ≥ m.
```
First sort the tournament by recursive pivoting: place every vertex beating the pivot before it, and every vertex it beats after it, then order each side recursively. Every reversed arc between the two sides is a distinct directed cyclic triangle with the pivot. These witnesses are never reused deeper in the recursion. Hence at most C reversals turn the tournament into a total order. Each reversal changes the L¹ degree deviation Σ|d_i−m| by at most two.

For a total order the one-bit graph is the inversion graph of a permutation of the original labels. Index positions and values 0 through 2m. A point with position i and rank j has inversion degree d'_i equal to the size of the symmetric difference between its predecessors in the two orders. Therefore |i−j|≤d'_i≤min(i+j,4m−i−j). Put a=i−m and b=j−m. It follows that
```
|d'_i−m| ≥ max(0, |a−b|−m, |a+b|−m) ≥ |a|+|b|−m.
```
Both centered coordinate lists are permutations of −m,…,m. Summing gives Σ|d'_i−m|≥2m(m+1)−(2m+1)m=m. The comparison under reversal gives Σ|d_i−m|+2C≥m, and squared integral deviations are at least absolute deviations. Subtracting m/2 from the naive odd-order upper bound gives exactly (n−2)m(m+1)/2, attained by the consecutive two-block construction.

## Consequence for an actual forward-link cone

Add a single outer vertex joined to all of Sh(n), as in the ordinal lifts. The cone is K4-free because Sh(n) is triangle-free. Color the spokes first. Each triangle consists of two spokes and a shift edge; when the spokes have the same color, its shift edge is forced opposite, otherwise its shift edge is unconstrained. Thus the number of two-edge-colorings without a monochromatic triangle is exactly Σ_(S⊆V) 2^|δS|. In particular the sharp maximum number of free link bits is the cut formula above; and its base-two log count is n³/8+O(n²). The large chromatic number of the forward link is compatible with many finite edge splits of its cone. It does not decide whether these splits commute across different outer vertices, nor whether Darby's entire graph has such a split.

```js
const ok=p=>{if(!p)throw Error("failed")};
let cases=0, hist=[];
for(let n=3;n<=7;n++){
 const map=Array.from({length:n},()=>[]),edges=[];let t=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){map[i][j]=t++;edges.push([i,j]);}
 const tri=[];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)tri.push([map[i][j],map[j][k],map[i][k]]);
 let best=0;
 for(let m=0;m<1<<(t-1);m++){
  let g=0,C=0;for(const [a,b,c] of tri){
   const u=m>>a&1,v=m>>b&1,w=m>>c&1;g+=u^v;C+=Number(u===v&&u!==w);
  }
  const deg=new Int8Array(n);
  for(const [k,[i,j]] of edges.entries())if(m>>k&1){deg[i]++;deg[j]++;}
  ok(2*(g+C)===deg.reduce((s,d)=>s+d*(n-1-d),0));
  best=Math.max(best,g);cases++;
 }
 const b=Math.floor(n/2);
 ok(best===(n-2)*b*(n-b)/2);
 hist.push(best);
}
console.log({cases,sizes:[3,4,5,6,7],maxCuts:hist});
```
