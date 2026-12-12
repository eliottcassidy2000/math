# A Hall theorem for the fixed quadrilateral budget on branching Gallai trees

Fix the labeled cyclic-triple bank of a strong tournament and choose the root phase. Suppose every linear node has at most five children. Let q be the number of unknown nonroot prime phases (some independently known phases may be omitted), and B the sum of binom(d_L,2) over linear nodes L. Form a bipartite graph with one vertex per unknown prime phase and one slot per five-child linear node. Join a phase to a slot precisely when the phase node is a strict ancestor of that linear node. If M is the maximum matching size, the exact nonadaptive quadrilateral budget is

  B + q − M.

Orders remain arbitrary, phases are independent, and queries are named undirected quadrilateral marks.

## Why pooling across branches cannot improve matching

Use the [normal form for quadrilateral banks](https://github.com/eliottcassidy2000/math/commit/7ef5528b59ff1675683c37c5db4b8c470bb66c9e), or keep its original extras as equation rows. Given one primary comparison for each child pair, two phase states with difference δ induce a disagreement graph on each linear node. Each pair's bit is δ of its ancestor reference (zero for an already known phase). There is an order collision precisely if each local disagreement graph is a difference of two orders. A repeat or pure phase query additionally imposes one linear equation on δ.

On at most four children every graph is a difference of orders. On five children the only exceptions are the twelve labeled pentagons, each with odd size (see exact replay). Consequently, a δ that makes the number of disagreeing edges even at every five-child linear node must be an order-collision candidate. These free parity conditions are linear; the row for a node is supported only on its strict ancestors. The rank of the matrix of these rows is at most M: any nonzero minor has a permutation of supported entries, i.e. a matching of its size. With e extra reads the combined rank is at most M+e. If this is less than q there is a nonzero δ satisfying all conditions. Its order collisions can be chosen independently at each node. So e≥q−M, even for banks trying to combine several phase masks in the same linear row.

Conversely take a maximum matching. At every matched linear node reference the five edges of a pentagon to its assigned phase and the other edges to the root. A wrong phase gives exactly a pentagon disagreement, impossible. Pin the q−M unmatched phases by one root-reference quadrilateral apiece. Thus the lower bound is attained.

The excess q−M is the Hall deficit max_S(|S|−|N(S)|). No general matching algorithm is needed here: walk up the Gallai tree, pooling unmatched five-child slots from descendants. At each unknown prime node consume one slot from that pool whenever available, and forward the others. Ancestor eligibility makes all available slots interchangeable above the current node. If an optimum would leave the current phase unmatched despite a free descendant slot, either insert the match or move the slot from a matched ancestor to the current phase, losing nothing. This gives a linear tree recursion for the exact budget, including arbitrary branch overlap.

The proof uses parity only as a lower-bound certificate: every undetectable-even phase difference can be realized as local order changes. It is not asserting that every odd disagreement is detected. The matched pentagon gives the required odd *nonrealizable* disagreement.

## Exact census of local order differences


```js
for(let n=2;n<=5;n++){
 const E=[],I=Array.from({length:n},()=>[]);for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){I[i][j]=I[j][i]=E.length;E.push([i,j]);}
 const O=[];
 function gen(a,s,x){if(a.length===n){O.push(x);return;}
  for(let i=0;i<n;i++)if(!(s>>i&1)){let z=x;for(const j of a)if(j>i)z|=1<<I[i][j];gen([...a,i],s|1<<i,z);}}
 gen([],0,0);
 const D=new Set();for(const a of O)for(const b of O)D.add(a^b);
 let miss=0;for(let m=0;m<(1<<E.length);m++)if(!D.has(m)){
  miss++;const d=Array(n).fill(0);E.forEach(([i,j],k)=>{if(m>>k&1){d[i]++;d[j]++;}});
  if(n!==5||d.some(x=>x!==2))throw Error("nonpentagon");
 }
 if(miss!==(n===5?12:0))throw Error("census");
 console.log({n,distinct:D.size,miss});
}
```
