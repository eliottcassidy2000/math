# Nine adaptive face reads on the dodecahedron, eleven fixed

The [three-to-five archive note](https://github.com/eliottcassidy2000/math/blob/8f8b6ec45d26ef7145066e2fe68cf367d3ebb284/research/collatz-five-bit-budgets-and-petersen-face-faults.md) finds the one-edge fault threshold on the dodecahedral lift. Here both input classes are read through **face parity only**, and the fault acts on an edge before any face is read. There are no additional faults on individual queries. The promise is clean (zero underlying face syndrome) versus a break at one unknown antipodal pair. No rereads and no need to locate the pair. The exact worst-case budgets are **11 fixed and 9 adaptive**.

## Proof of the two lower bounds and the fixed upper bound

Work in the dual icosahedron I. Let B be the set containing the zero word and the 30 incidence words of edges. Let D be the six antipodal incidence words, each translated by B. A single edge fault toggles its two incident face checks, so B and D are exactly the sets of received face words. They are disjoint: the symmetric difference of at most two edges cannot have odd boundary at an antipodal pair, whose distance is 3. Thus *all* face parities retain enough information for this particular promise, even though arbitrary edge-distance information need not survive.

For any pair of omitted face bits x,y, start at the antipodal pair x,x'. Move x' to y along a path of at most two edges (y differs from x; the unique distance-three vertex from x' is x). Put one path edge on each side when the length is two. The resulting clean and broken received words differ exactly on x,y. Therefore a fixed bank cannot omit two bits. It can omit one because every received word has even weight.

On the all-zero adaptive transcript, any nonadjacent pair of unqueried vertices x,y is itself a possible nonzero received syndrome in D: it is antipodal or one move from antipodal. This follows from the pole-and-rings labeling below, where d(x',y)=3−d(x,y), or by transitivity and inspection from a pole. The unqueried set must be a clique, and I has clique number 3 (each vertex's five neighbors induce a pentagon). Hence at least nine reads on that branch.

## Exact adaptive upper certificate

Labels: north 0; upper ring 1–5; lower ring 6–10; south 11. Upper i and lower i and i−1 are adjacent, cyclically indexed. The exact recurrence below tries each unread bit; it branches only on its observed value. It returns 9. A possible all-zero order is 0,1,2,3,4,6,8,11,7, leaving the triangle {5,9,10}. At the first 1 along this order the remaining budgets are respectively 6,5,4,4,4,3,2,1,0. There are 31 clean and 156 broken words; 36 of the latter have weight two.

```js
const E=[];
for(let i=0;i<5;i++){
  let j=(i+1)%5;
  E.push([0,1+i],[11,6+i],[1+i,1+j],[6+i,6+j],
         [1+i,6+i],[1+i,6+(i+4)%5]);
}
const d=Array.from({length:12},(_,i)=>Array.from({length:12},(_,j)=>i===j?0:99));
for(const [i,j] of E)d[i][j]=d[j][i]=1;
for(let k=0;k<12;k++)for(let i=0;i<12;i++)for(let j=0;j<12;j++)
  d[i][j]=Math.min(d[i][j],d[i][k]+d[k][j]);
const B=[0,...E.map(([i,j])=>(1<<i)^(1<<j))];
const P=d.flatMap((row,i)=>row.flatMap((z,j)=>z===3&&i<j?[(1<<i)^(1<<j)]:[]));
const D=[...new Set(P.flatMap(p=>B.map(b=>b^p)))];
const memo=new Map();
function f(s,v){
  const key=s*4096+v;
  if(memo.has(key))return memo.get(key);
  if(!B.some(x=>(x&s)===v)||!D.some(x=>(x&s)===v))return 0;
  let a=13;
  for(let i=0;i<12;i++){
    const b=1<<i;
    if(!(s&b))a=Math.min(a,1+Math.max(f(s|b,v),f(s|b,v|b)));
  }
  memo.set(key,a);
  return a;
}
if(B.length!==31||P.length!==6||D.length!==156||f(0,0)!==9)throw Error("replay");
```

## Transfer and limitation

In any connected dual graph X with an arbitrary family of named pair breaks, one-edge syndrome noise is correctable from the full face word iff each allowed pair has distance at least 3. For a fixed coordinate bank, an omitted set U is allowed iff the boundary of no allowed pair translated by the boundaries of at most two edges is supported inside U. The paired fixed-bank obstruction is therefore about the **difference** of two possible fault owners. The adaptive zero branch need only exclude dirty words reachable using **one** edge. In the icosahedral case these become, respectively, capacity one and clique number three. This is an actual 3-to-5 geometry mechanism, not a supply of five independent physical Collatz queries. A Collatz application needs a realized boundary-incidence model on its marked cells.
