# The Gilbreath buffer is a cut bound on perfect matchings

The [verified read-bank cubes](https://github.com/eliottcassidy2000/math/blob/eef44af43478978b7ec074471826d9b07b49df6b/research/gilbreath-bank-cubes-binomial-visit-law-and-log-concavity.md) consist of four independent swaps. Their inverse oracle certifies that a bank inside a cube's union must retain one read per pair. This makes the arbitrary-cap model exact for shortest routes *within each of the three cubes*: every swap must add before dropping, and there is no other condition except the spare capacity.

## One bijection, all capacities

Take d changed read pairs and order the 2d single-address operations left to right. Match the add and drop of each swap. Forgetting the swap names yields a perfect matching of the ordered 2d positions; a matching edge crosses a cut exactly while the corresponding swap is open. Conversely label the matching edges by the d named swaps, opening each edge at its earlier endpoint. Thus each matching contributes d! different schedules, and the spare capacity is exactly the maximum number of crossing edges at a cut.

For a buffer of b spare slots, weight each visit to occupancy b by z. Let M_b(d,z) count those ordered matchings with weight z per visit. Reading the open endpoint count produces a Dyck walk capped at b. A downstep from h has h choices of which opening to close; an upstep to b contributes z. Therefore the generating series in the number of pairs is the finite continued fraction

    sum_(d>=0) M_b(d,z) t^d = 1/(1 - t/(1 - 2t/(.../(1 - b z t)))),

with numerators 1·t,2·t,…,(b−1)·t,bzt in order. Equivalently set E_b=1 and E_h=1/[1-(h+1)t z^[h+1=b] E_(h+1)]; the answer is E_0. The named schedule count is d! M_b(d,z). In particular b=2 recovers d!(1+2z)^(d−1) for d≥1. At b=3 the normalized generating series is

    (1-(2+3z)t)/(1-(3+3z)t+3zt²).

For opposite corners of the four-cubes, the exact schedule counts at caps 2, 3, 4 are respectively **648, 1,944, 2,520**; at cap 3 the visit polynomial is 648+864z+432z². If one wants a spectral formulation at z=1, the walk-count matrix is diagonally similar to the symmetric tridiagonal matrix with off-diagonal entries √1,…,√b. Its characteristic polynomial is given by the probabilists' Hermite recurrence p_(j+1)=X p_j−j p_(j−1), p_0=1, p_1=X. This is a finite transfer in the same sense as a wall overlap graph, not a model of prime input or Rule 30 dynamics.

## A literal six-point relation to the Petersen/doily archive

With three swaps the 15 unlabeled schedules without a cap are exactly the 15 perfect matchings of K6, the same synthemes used in [the Petersen repair coordinate system](https://github.com/eliottcassidy2000/math/blob/4d4a5676bce91f2ad2f778018adf1b2edab4bad9/research/riemann-petersen-subset-sum-doily-and-pollock-reflection.md). Use adjacency when two matchings share an edge, not the graph of add/delete operations. A two-slot cap keeps exactly nine matchings. Split the clock after position three. Since the crossing count there is odd, the retained matchings have exactly one middle-crossing edge. Its two endpoints give a 3×3 grid position; the two other edges are then forced. Sharing an edge is exactly sharing a row or a column, giving the **3×3 rook graph**. The excluded six matchings cross the middle in all three edges and are permutations of three endpoints; sharing an edge means differing by a transposition. Their induced graph is **K3,3**, with the two shores given by permutation parity. Each retained matching has two excluded neighbors, one on each shore. This is a graph on matchings; it is not a claim that the reconfiguration graph itself is a Petersen or Kuratowski graph.

## Replay

```js
function counts(d,b){
 let A=Array.from({length:b+1},()=>Array(d+1).fill(0));A[0][0]=1;
 for(let j=0;j<2*d;j++){
  const B=A.map(r=>r.map(()=>0));
  for(let h=0;h<=b;h++)for(let v=0;v<=d;v++)if(A[h][v]){
   if(h<b)B[h+1][v+Number(h+1===b)]+=A[h][v];
   if(h>0)B[h-1][v]+=h*A[h][v];
  }
  A=B;
 }
 return A[0];
}
for(let b=2;b<=4;b++){
 const a=counts(4,b).map(x=>24*x);
 if(a.reduce((s,x)=>s+x,0)!==[648,1944,2520][b-2])throw Error("count");
 if(b===3&&a.join()!=="648,864,432,0,0")throw Error("spectrum");
}
function match(a){
 if(!a.length)return [[]];
 return a.slice(1).flatMap(i=>match(a.filter(x=>x!==i&&x!==a[0])).map(Q=>[10*a[0]+i,...Q]));
}
const M=match([0,1,2,3,4,5]);
const crossing=e=>Math.floor(e/10)<3&&e%10>=3;
const yes=M.filter(Q=>Q.filter(crossing).length===1),no=M.filter(Q=>Q.every(crossing));
const adj=(A,B)=>A!==B&&A.some(e=>B.includes(e));
if(yes.length!==9||no.length!==6||yes.some(A=>yes.filter(B=>adj(A,B)).length!==4||no.filter(B=>adj(A,B)).length!==2)||
 no.some(A=>no.filter(B=>adj(A,B)).length!==3))throw Error("matching graph");
```
