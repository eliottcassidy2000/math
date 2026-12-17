# A twenty-word test for Petersen closed circuits

For the [trusted-pentagon, closed-circuit audit](https://github.com/eliottcassidy2000/math/blob/72d6d05c0ac8ce08e4be2bf8339258a501a1c02b/research/hardy-petersen-closed-circuit-all-fault-slope.md), the universal distance of *any* bank is determined by twenty support tests: ten binary weight-two color words, five binary weight-four color words, and five order-three color words. The latter consist of four copies of a nonzero order-three mark and its negative at the exceptional color. These rank the universal bank, not the full edge phase.

Write h_ij for pair counts, o_i for singleton counts, H=sum h_ij, O=sum o_i and D_i=sum_(j!=i) h_ij. The exact conditions for distance at least d are:

    D_i+D_j-2h_ij+o_i+o_j >= d    (10 binary weight-two tests)
    D_i+O-o_i >= d               (5 binary weight-four tests)
    H-D_i+O >= d                 (5 ternary tests).

To prove sufficiency, it is enough for each nonzero color word to contain one test word's report support. With two or three nonzero colors, take a binary weight-two test supported on any two of them: for three colors their pair sums are each the negative of the remaining nonzero mark. With four colors, take its binary weight-four test, whose pair support is just the star to the zero color. With all five nonzero, draw the zero-sum pair graph. If it has an isolated vertex, take the binary weight-four test whose zero color is that vertex: all its star edges and four singles are detected. Otherwise the component sizes are 5 or 3+2. Each component is a clique on one order-two element or a complete bipartite graph on opposite distinct elements. A size-two component sums to zero and a size-three component sums to a nonzero element, ruling out 3+2. A size-five clique has nonzero sum, and a 3+2 bipartition in a connected component has nonzero sum as well. The remaining 4+1 complete bipartite case is exactly the order-three test. Necessity holds because the binary words are realized over mod-four flags and the order-three words over mod-three flags.

## Exact small budgets through distance eight

The previously known distances 1 through 4 have (reads, traversal) = (4,24),(5,30),(7,44),(8,52). The new distances 5 through 8 have

| d | reads | traversal | a cheapest bank |
|---|---:|---:|---|
| 5 | 11 | 70 | all pairs except 12; singles 4,5 |
| 6 | 12 | 78 | all pairs except 12; singles 3,4,5 |
| 7 | 14 | 92 | all pairs; singles 2,3,4,5 |
| 8 | 15 | 100 | all pairs and singles |

For d=5 and d=7 the linear lower bound misses by one read. The following small enumeration excludes the only leftover candidate sizes, 10 and 13 respectively. The lower bound already excludes smaller sizes. At each winning size the binary weight-four sum bound forces O>=ceil((5d-2*(H+O))/2), giving the listed traversals, and any larger read count costs at least as much (also apply this same inequality at size 12 for d=5 and size 15 for d=7). Nonagons can always be replaced by shorter hexagon reads of the same type up to sign. Repeats are allowed by the enumeration.

```js
const E=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)E.push([i,j]);
function exists(d,k){
 for(let O=0;O<=k;O++){
  const H=k-O,h=Array(10).fill(0),D=Array(5).fill(0),o=Array(5).fill(0);
  if(3*H+2*O<5*d||2*H+4*O<5*d)continue;
  function singles(i,left){
   if(i===5)return left===0&&E.every(([a,b],e)=>D[a]+D[b]-2*h[e]+o[a]+o[b]>=d);
   for(let x=0;x<=Math.min(left,D[i]+O-d);x++){
    o[i]=x;if(singles(i+1,left-x))return true;
   }
   return false;
  }
  function pairs(i,left){
   if(i===10)return left===0&&D.every(x=>H-x+O>=d)&&singles(0,O);
   const [a,b]=E[i];
   for(let x=i===9?left:0;x<=left;x++){
    h[i]=x;D[a]+=x;D[b]+=x;
    if(pairs(i+1,left-x))return true;
    D[a]-=x;D[b]-=x;
   }
   return false;
  }
  if(pairs(0,H))return true;
 }
 return false;
}
console.log(exists(5,10),exists(7,13)); // false, false
```

This finite obstruction depends on actual coefficient lifts and does not establish Hardy–Littlewood cancellation.
