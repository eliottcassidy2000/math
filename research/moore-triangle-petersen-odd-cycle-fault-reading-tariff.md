# From the Pythagorean triangle to Petersen: exact cycle read budgets

The [Collatz hidden-scale theorem](https://github.com/eliottcassidy2000/math/blob/e3346d3d4650a495406b4431989df251f8d3fea3/research/collatz-hidden-scale-adaptive-one-bit-error-exact-budget.md) is about two fixed opposing class patterns in each band. It gets distance three, then uses separate common locator bits. Here is a graph model where **3→5 is an actual fault threshold**, and the geometry changes the cost beyond the threshold. It is a different promised input family, not a claim that Collatz’s central cell automatically supplies pentagon reads.

At a named scale, put a bit on each edge of a graph. The input is all zero, or the indicator of an unknown shortest odd cycle. Decide empty versus marked, with at most e wrong bit reports and no physical edge reread. If copies are indexed by a hidden scale, only one graph can be active. In the Petersen instance the bit can literally be assigned to an **antipodal pair of dodecahedron edges**, but it is one report on that pair, not two independent reports.

## The actual geometric links

* The archived [Berggren tetrahedron](https://github.com/eliottcassidy2000/math/blob/81f7f5adf310099c64a1a3e921c0f26f93d138a4/research/berggren-tetrahedron-local-smith-three-five.md) has the parent Pythagorean triple and its three genuine children as four vertices in space. Its determinant has no full-rank projective address mod 3 and exactly two mod 5, the roots ±2 of −1. This is an arithmetic opening, not a regular tetrahedron or a degree-three tree.
* The [two-rail construction](https://github.com/eliottcassidy2000/math/blob/098fffc807ebc2d7f8c5d31e499bd79d9bbebfb7/05-knowledge/results/sixtyfive_double_orientation_moore_square_covers_20261209/README.md) uses that same root 2 (from the Euclid pair (2,1) for (3,4,5)): put step 1 on a five-cycle, step 2 on its pentagram mate, then join equal labels. The third edge gives Petersen, G(5,2). It is a literal antipodal quotient of the dodecahedral graph G(10,2), by reducing the two rim labels mod 5; see [Waller's graph-cover construction](https://www.cambridge.org/core/journals/bulletin-of-the-australian-mathematical-society/article/double-covers-of-graphs/4C6C74E71345E1C2C1048853BF638F4D) and [García-Marco–Knauer](https://link.springer.com/article/10.1007/s10801-023-01282-y).
* There are two separate axes. Holding Moore diameter two fixed takes the degree-two **pentagon** to the degree-three Petersen graph, so the distance does **not** increase there; the number of possible marked pentagons does. The triangle belongs to the degree-two diameter-one case. The 3→5 comparison combines the odd-cycle minimum with the degree change, rather than calling C₃ and Petersen Moore graphs of the same diameter (cf. [Hoffman–Singleton](https://doi.org/10.1147/RD.45.0497)).
* There is even a metric right triangle in the Platonic model, different from the integer Berggren triples. On the usual dodecahedron coordinate shell, a cube corner (1,1,1) and a point (0,v,u) have common radius √3 iff u²+v²=3. Equating the squared cross-edge length 6−2(u+v) with the squared short sign-flip edge 4v² forces u−v=1. Together the equations give uv=1 and (u,v)=(φ,φ⁻¹). This is the exact right-triangle condition plus a new equal-edge condition, not a rational Pythagorean triple.

## What one scale costs

| Carrier and marked alternatives | 1 error: fixed / adaptive | 2 errors: fixed / adaptive |
| --- | ---: | ---: |
| Triangle, its unique cycle | 3 / 3 | impossible |
| Pentagonal ring, its unique cycle | 3 / 3 | 5 / 5 |
| Petersen, just six projected face pairs | 9 / 8 | 15 / 12 |
| Petersen, all twelve pentagons | 9 / 8 | 15 / 13 |

The last two rows use the same 15 positions. Of the twelve Petersen pentagons, six lift to two five-cycles in the dodecahedron (the opposing face pairs), and six lift to single ten-cycles. This is checked by lifting the edges mod 10 in the replay. At two errors, allowing those latter histories costs **one extra adaptive read** but no extra fixed edge. The difference is about which pentagons are allowed, not just their length.

## Fixed budgets by a five-color rule

Think of the triangle as KG(3,1) and Petersen as KG(5,2): vertices are k-sets of a (2k+1)-set, edges join disjoint sets. Color each edge by its unique omitted element. If an odd cycle missed a color x, membership of x would toggle at every step, impossible on closing an odd cycle. Thus the shortest odd cycles have length 2k+1 and use each color once; existence follows from cyclic blocks of k consecutive elements with starting positions advanced by k each time modulo 2k+1. A color has (1/2)binom(2k,k) edges. By edge transitivity each edge meets the same proportion (2k+1)/|E| of shortest odd cycles, so any fixed bank hitting every such cycle in at least t edges costs at least t·binom(2k,k)/2, and sampling t full colors attains it. Error correction needs t=2e+1, the distance from the empty word after projection. In the dodecahedral-face-only case each Petersen edge is incident to exactly two projected faces, giving the same lower bound, and the same colors attain it.

The promise matters even for fixed samples: if the input may be any nonzero binary cycle-space word, not just a pentagon, Petersen needs **ten** fixed reads at one error. To see this, the unqueried edges must be a forest or one of their cycles is invisible. Contract that forest. A projected distance of at least three means the contraction has neither a loop nor parallel edges, since either gives a cycle with at most two queried edges (lift with forest paths). Omitting at least six leaves at most four vertices, and too many retained edges for a simple graph: if j is the remaining vertex count, there are j+5 edges with j≤4. Conversely omitting the five spokes gives K₅ and attains distance three.

## Adaptive budgets

The exact single-scale entries for Petersen are verified by the finite recurrence below. A state contains the candidate pentagon masks by exact errors already spent, the errors still usable by the empty input, and the set of unread edges. Update both reply branches and stop when one class is gone. A lower bound comes from the all-zero transcript: it has to hit every candidate pentagon at least e+1 times. Thus no depths below 6 or 9 respectively need to be searched in the Petersen models.

For G hidden Petersen copies and one wrong bit, the sharp fixed cost is 9G; the adaptive cost is **between 6G and 6G+2**, with sharp value 8 at G=1. To get the upper bound, test two full colors in each but the final band. Two zero triples discard the band. At least two ones reject the global empty word. Exactly one one spends the error for anyone still possible: a true local cycle should have two ones, while a cycle in another band or an empty input should have none. Query a third color here and a single color in each remaining band if needed. If the ambiguity occurs in position j<G this costs at most 6j+3+3(G−j)≤6G. If the first G−1 bands were clean, use the exact eight-read algorithm on the last. This is the direct feedback counterpart of the Collatz locator argument; here locators are full color classes with exactly one live edge, rather than individual bits common to both break classes.

## Replay (JavaScript)

```js
const pc=x=>{let r=0;while(x){x&=x-1;r++}return r;};
const edges=[];
for(let i=0;i<5;i++)edges.push([i,(i+1)%5],[i,5+i],[5+i,5+(i+2)%5]);
const nbr=Array.from({length:10},()=>[]);
edges.forEach(([u,v],i)=>{nbr[u].push([v,i]);nbr[v].push([u,i]);});
const f=new Set();
for(let i=0;i<10;i++){function visit(u,a,b,k){if(k===4){for(const [v,x] of nbr[u])if(v===i)f.add(b|1<<x);return;}for(const [v,x] of nbr[u])if(!(a>>v&1))visit(v,a|1<<v,b|1<<x,k+1);}visit(i,1<<i,0,0);}
const cycles=[...f];const opt=[];
for(let d=1;d<=5;d++){
 let b=16,w=null,count=0;
 for(let S=0;S<32768;S++){const n=pc(S);if(n>b)continue;
  if(cycles.every(C=>pc(C&S)>=d)){if(n<b){b=n;count=0;}count++;w=S;}
 }
 opt.push([d,b,w,count,edges.filter((_,j)=>w>>j&1)]);
}

const E20=[];
for(let i=0;i<10;i++)E20.push([i,(i+1)%10],[i,10+i],[10+i,10+(i+2)%10]);
const lift = j=>{const [u,v]=edges[j];return E20.filter(([p,q])=>{const red=w=>w%10%5+(w>=10?5:0);return (red(p)===u&&red(q)===v)||(red(q)===u&&red(p)===v);});};
const face=[];
for(const C of cycles){const uses=edges.map((_,j)=>j).filter(j=>C>>j&1).flatMap(lift);const q=[uses[0][0]],seen=new Set(q);for(let i=0;i<q.length;i++)for(const [a,b] of uses){const y=a===q[i]?b:b===q[i]?a:-1;if(y>=0&&!seen.has(y)){seen.add(y);q.push(y);}}if(q.length===5)face.push(C);}

function solve(e){
 let Q=edges.map((_,i)=>cycles.reduce((x,w,j)=>x|((w>>i&1)<<j),0)), n=Q.length, U=(1<<cycles.length)-1;let searched=0;
 const memo=new Map();
 const bands=(q,layers,r,d)=>{
  if(!layers.some(Boolean)||r<0)return true;
  if(!d)return false;
  let key=[q,r,d,...layers].join();
  if(memo.has(key))return memo.get(key);
  searched++;
  for(let i=0;i<n;i++)if(q>>i&1){
   const R=q^(1<<i), mask=Q[i], inv=U^mask;
   function adv(p,b){return layers.map((x,j)=>(x&p)|((j?layers[j-1]:0)&b));}
   if(bands(R,adv(inv,mask),r,d-1)&&bands(R,adv(mask,inv),r-1,d-1)){memo.set(key,true);return true;}
  }
  memo.set(key,false);return false;
 };
 const L=[U,...Array(e).fill(0)];
 for(let d=3*(e+1);d<=3*(2*e+1);d++){if(bands((1<<n)-1,L,e,d))return [e,d,searched];}
}
const all=[solve(1)[1],solve(2)[1]];
cycles.splice(0,cycles.length,...face);
const named=[solve(1)[1],solve(2)[1]];
if(all.join()!=="8,13" || named.join()!=="8,12" || face.length!==6 ||
   opt.map(x=>x[1]).join()!=="3,6,9,12,15") throw Error("budget mismatch");
console.log({all,named});
```
