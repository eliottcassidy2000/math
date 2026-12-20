# One false fence read: six with feedback, and a contingency cube

This extends [Hardy's eleven-read fixed bank](https://github.com/eliottcassidy2000/math/blob/fcf30473c07c89c73bb8e6100650d584a884557f/research/hardy-gilbreath-fence-one-error-repeated-named-reads.md) and [Cauchy's fixed-table repair charts](https://github.com/eliottcassidy2000/math/blob/e98a165944d46b20fe975d773947052843726a9a/research/cauchy-gilbreath-permutation-repairs-fixed-contingency-table.md). Two identification results, not counts of tree inventories or proof of prime adjacency.

## Exactly six adaptive reads with one wrong reply

On the [61 optimal CRT fence classes](https://github.com/eliottcassidy2000/math/blob/3d1cf9dc5681911e5f2c82d95ca2fe9c62d70e21/research/gilbreath-span-200-optimal-fence-census-and-permutation-components.md), arbitrary repeats cannot succeed in five reads, but six reads suffice, **with at most one repeated read on any path**. All sharp first primes with unlimited repeats are 37,41,43,47,53,61,67,71; a strategy obeying the one-repeat cap starts at 37. Fault = one wrong answer, not a prime that persistently returns wrong values.

Let S,T be the sets still compatible with zero or one errors. For the reported residue whose agreement set is G, transition to (S∩G,(T∩G)∪(S\G)). A residue absent among all living candidates gives (∅,S). Require every feasible answer to be accepted by the next layer; stop when there is at most one candidate. An uninformative prime can be skipped safely: the common truthful report spends a read without changing either set, so that branch's continuation already works without the query. This is the exact minimax recurrence. To certify the sharper upper bound, keep an unread/used mask and decrement the repeat budget only on a previously read prime.

Using residue arrays A and P from the pinned census, this standalone core checks both boundaries. The unrestricted search including the optimal-root test visited 9,882 memoized states; the bounded search visited 146,798 states.
```js
const W=A.map((_,i)=>1n<<BigInt(i)), F=W.reduce((a,b)=>a|b,0n);
const Q=P.map((p,j)=>{
  const m=new Map;
  A.forEach((a,i)=>m.set(a[j],(m.get(a[j])||0n)|W[i]));
  return [...m.values()];
});
const C=new Map;
function step(S,T,k,U,b,j){
  const bit=1<<j, repeat=b<0?0:Number(Boolean(U&bit));
  if(b>=0&&repeat>b)return false;
  const N=b<0?0:U|bit, next=b-repeat;
  const G=Q[j].map(g=>g&(S|T)).filter(Boolean);
  return G.length>1 &&
    G.every(g=>can(S&g,(T&g)|(S&~g),k-1,N,next)) &&
    (G.length===P[j] || can(0n,S,k-1,N,next));
}
function can(S,T,k,U,b){
  const V=S|T;if(!(V&(V-1n)))return true;if(k<=0)return false;
  const key=[S,T,k,U,b].join("/");
  if(!C.has(key))C.set(key,P.some((_,j)=>step(S,T,k,U,b,j)));
  return C.get(key);
}
if(can(F,0n,5,0,-1))throw Error("five insufficient");
if(!can(F,0n,6,0,1)||!step(F,0n,6,0,1,P.indexOf(37)))throw Error("six sufficient");
if(P.filter((_,j)=>step(F,0n,6,0,-1,j)).join()!=="37,41,43,47,53,61,67,71")throw Error("roots");
```

## Fixed-table comparison: the six-register read game

The unknown is now a full named permutation realizing public M. A query names one actual row label and reads its actual image. Form the conflict graph on nonempty row types, joining two whose supports share a column type. If α is its independence number and n is the number of labels, the exact noiseless fixed budget is **n−α**. Two unread labels in the same row can always swap. Two unread labels in differing rows can swap in a completion iff their types share a column type (one can assign both to that type first). Conversely, one unread label per selected independent row type has its column type determined by the residual table and the actual remaining slot there is unique. For one flagged erasure, the fixed budget is **n minus the number of isolated cells of mass one**. Indeed a label omitted from the bank cannot share a row with anyone: erase a read on that row or already have an ambiguity. Its forced column type likewise cannot have another label. These isolated singletons are already known; read all others, then infer one erased image by the permutation property.

An adaptive state is simply the residual count matrix C. The recurrence is
```
D(C)=0 if every row and column sum is at most 1;
D(C)=1+min_(i with positive row sum) max_(j:C_ij>0) D(C−E_ij) otherwise.
```
All labels of an unread row are exchangeable, as are still-free slots within a column; this proves the recurrence at every depth. A nonmatching residual table gives either a two-row or two-slot transposition and is not identifiable.

For M=J_3−I_3 there are six physical registers and 64 permutations. The fixed versus adaptive budgets are **5 versus 4** without faults and **6 versus 5** with one flagged erasure. To see the four-read strategy, let the three row types support {x,y},{y,z},{z,x}. Read one label in the first row, and rename so its unread label needs x. Then query the other row type supporting x: if its unread label needs z, finish by reading the whole third row. If it needs x, finish by reading one of the two unresolved x labels and one label of the third row. In either case the remaining two labels need distinct types. For a three-read lower bound one must query each row exactly once; the adversary chooses the common type of the first residual label and another row, and reserves that common type in the other row. An erasure on the first query gives a worst-case lower bound of five; conversely finish at five by reading all other labels if an erasure occurs. For g disjoint copies, budgets are 5g versus 4g without faults and 6g versus 4g+1 with one flagged erasure, since separate adversaries can force each copy's budget and spend the single erasure in one copy.

The six-register separation is minimal. The recurrence checked 236,247 integer tables with 2–4 nonempty row/column types and totals 3–8, by generating weak compositions of each total into R·C cells and removing zero types. No smaller witness occurs there. For totals at most five, any missing shape has only one row or column type, or has at least five positive types on an axis and hence all singleton types there. One type is immediate; all singleton rows force each label's column type and give independent unrestricted permutations inside the columns; all singleton columns give independent unrestricted permutations inside the rows. Their fixed and adaptive optima coincide.

**Tournament dictionary.** The 64 states here are not just another occurrence of 64. Each of the three named row-pair swaps and three named slot-pair swaps defines a commuting involution; the resulting (C₂)^6 action is free and transitive because every occupied cell has mass one. Thus their repair graph is the six-cube, exactly the graph of flips on the six edges of a labeled four-vertex tournament after assigning those edges indices. It does not identify quotient tournament classes, and a named physical-image probe is not a single cube-coordinate read. More generally, with entries zero or one the fixed-table repair graph is the Cartesian product of the complete-transposition Cayley graphs of the symmetric groups on the row and column types; free transitivity follows by fixing every cell's single assignment. The coincidence with the user's 64 five-vertex tilings still needs a separate carrier map.
