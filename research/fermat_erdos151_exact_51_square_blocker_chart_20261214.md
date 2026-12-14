# The limiting 48-square chart has exact square-blocker price 51

In the all-simple K_(4,5) minus one support chart of [the degree-nine no-touch atlas](https://github.com/eliottcassidy2000/math/commit/c3cd790fdf1b653d209543c19328c82ec716b942), the minimum number of outside blockers that cover every square exchange **while remaining triangle-free with the forced edges and keeping all exterior degrees at most eight** is exactly 51. This is an exact boundary of this local certificate family, not a graph counterexample or a bound on the full problem.

The lower bound is [the 117 two-star proof](https://github.com/eliottcassidy2000/math/commit/ea46586b6f7d599368a2f3beaf61c59d53714e10), also obtained independently in the [vertex-cover formulation](https://github.com/eliottcassidy2000/each-problem/blob/b979d384cf79cb1c5f171b1801b20d3c61553e8a/erdos-151/no-touch-117-mate-blockers-vertex-cover.md). At most 50 blockers either put a diagonal in every square (forcing a triangle on the complete 4×4 subgrid) or leave a set of missing diagonals so large, relative to the available row/column blockers, that its only candidate is a product of two full stars. The deleted cell rules out that product.

For the upper witness delete the cell (row 0,column 0) in a 4×5 grid. Put an exterior representative at every remaining cell, with label 5r+c. Leave the square on rows 0,1 and columns 1,2 without a diagonal. Choose one diagonal for each of the other 47 squares, then assign that last square's four mate variants to four distinct representative–mate blockers. Their targets are, in order:
    row 0 → cell 6; row 1 → cell 2; column 1 → cell 7; column 2 → cell 1.
Every mate is paired with a representative not incident to its parent. The resulting graph of forced incidences plus these 51 proposed blockers is triangle-free; its exterior maximum degree is exactly eight. Its parents still carry only the ambient free contacts specified by the chart; this witness is not claiming a completion to a 40-vertex graph with no safe ten-set.

This also concretely explains why [the 123-edge open-wedge proof](https://github.com/eliottcassidy2000/math/commit/b2bada44d6100739264b679f444b57b448381f0d) is strictly stronger than perfect optimization over the squares. For example take the two supports in row 2 at columns 3 and 4. Neither representative has a blocker to the opposite column mate, and those two column mates are nonadjacent in the forced graph, so the open-wedge exchange survives even though every square variant is blocked.

## Literal replay

Parents are 0…8. Their mates are 9…17; exterior representatives use 18+cell, with label 18 unused. The forced edges in this chart are the parent–mate edges, the two parent contacts of each representative, and mate–mate edges corresponding to supports. There are no support triangles. The tests are all integer graph checks.

```js
const RR=[[1,8],[4,6],[3,7],[4,7],[3,9],[2,11],[3,11],[4,11],[2,13],[2,14],[3,14],[1,17],[1,18],[1,19],[2,18],[4,17],[3,19],[5,11],[7,10],[8,10],[9,10],[6,12],[8,11],[6,14],[8,12],[9,12],[8,14],[5,16],[5,17],[5,18],[5,19],[7,16],[6,18],[6,19],[7,18],[9,17],[9,18],[11,15],[12,15],[13,15],[10,19],[12,16],[13,16],[14,16],[13,17],[14,17],[13,19]];
const RM=[[0,6],[1,2],[5,7],[6,1]]; // mate parent, cell
const A=Array.from({length:38},()=>new Uint8Array(38));
function add(a,b){if(a===b||A[a][b])throw Error("duplicate");A[a][b]=A[b][a]=1;}
for(let i=0;i<9;i++)add(i,i+9);
for(let t=1;t<20;t++){const a=Math.floor(t/5),b=4+t%5;add(a,18+t);add(b,18+t);add(a+9,b+9);}
for(const [a,b] of RR)add(a+18,b+18);
for(const [r,t] of RM){if(A[r][18+t])throw Error("incident mate");add(r+9,18+t);}
if(RR.length+RM.length!==51)throw Error("budget");
for(let a=0;a<38;a++)for(let b=a+1;b<38;b++)if(A[a][b])
 for(let c=b+1;c<38;c++)if(A[a][c]&&A[b][c])throw Error("triangle");
for(let a=9;a<38;a++)if(A[a].reduce((x,y)=>x+y,0)>8)throw Error("exterior degree");
let squares=0, count=0;
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let c=0;c<5;c++)for(let d=c+1;d<5;d++){
 const C=[5*a+c,5*a+d,5*b+c,5*b+d];if(C.includes(0))continue;squares++;
 const diagonal=A[C[0]+18][C[3]+18]||A[C[1]+18][C[2]+18];
 if(diagonal)count++;
 for(const r of [a,b,c+4,d+4])if(!diagonal&&!C.some(t=>A[r+9][t+18]))throw Error("unblocked variant");
}
if(squares!==48||count!==47)throw Error("square counts");
if(A[13+18][8+9]||A[14+18][7+9]||A[7+9][8+9])throw Error("wedge unexpectedly blocked");
```
