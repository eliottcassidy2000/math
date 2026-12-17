# A mod-3 plateau veto and exact wheel saturation horizons

Let \(g_0,g_1,\ldots\) be positive integer half-gaps at most \(G\), with \(G\ge5\) and \(G\equiv2\bmod3\). Assume their cumulative positions avoid zero modulo 3 for one common origin. (For a prime run above 3, use the origin equal to its first prime divided by 2 in the residue field.) Let \(b_t\) be the left edge of their absolute-difference array, and \(S_r=\sum_{0\le t<r}b_t\).

**For every \(r\ge2\), \(S_r\le (G-2)r+3\).** The bound is sharp on a mod-3 tape. More precisely, equality holds exactly when the length-\(r\) half-gap word begins \(G,1\) and the remaining adjacent half-gaps change by one at each step. Thus sharpness over an additional prime bank is a finite word reachability problem, not a search over difference triangles.

## Proof

The first-fold cap is \(D=G-1\). A first-fold value \(D\) requires neighboring gaps \(1,G\) in one order. A neighboring first-fold zero would repeat one of those two gaps. Neither 1 nor \(G\) can repeat at adjacent places, since the three successive positions would then exhaust the residues mod 3. So no adjacent first-fold pair is \((0,D)\) or \((D,0)\). The entire next row is bounded by \(D-1=G-2\), an absorbing cap. Summing \(b_0\le G,\ b_1\le D,\ b_t\le D-1\) for \(t\ge2\) proves the bound.

Equality begins with \(G,1\). For \(r\ge3\), obtaining \(b_2=D-1\) then requires the next first-fold value to be 1. At all subsequent equality steps the neighbor feeding the edge must be zero: the alternative \(2(D-1)\) exceeds the cap. A row whose first \(m\) iterated edge values are all zero has its first \(m\) input entries zero, by induction: the first new input entry above a zero triangle propagates unchanged to the edge. Applied to the right-hand second-fold tail, this forces the remaining adjacent first-fold values to equal 1. The converse follows directly, since a constant right first-fold tail of ones folds to zeros. An infinite witness modulo 3 is \(G,1,2,1,2,\ldots\) starting at residue 2.

For a large half-gap immediately to the left, the [aperiodic exposed-edge formula](https://github.com/eliottcassidy2000/math/blob/aff0dbc38619fed382f99d91d0792944d6e6597f/research/littlewood-gilbreath-sharp-aperiodic-single-gap-edge-threshold.md) makes \(1+S_r\) the exact largest input compatible with a binary edge at fold \(r\). This lowers the unconstrained cap by \(r-2\) and identifies the entire extremal family. It does not control a pair of interacting defects or transfer a local edge statement to the prime-2 wall.

## Extra prime guards

For a squarefree odd wheel \(P\) divisible by 3, store the current unit residue and the last gap. Allow a move exactly when the gap changes by one, stays in \([1,G]\), and the new residue is again a unit. Initialize after \(G,1\). All equalities at a given length are exactly the paths of that length. A repeated reachable state set implies an arbitrarily long path (and a reachable cycle); an empty set proves a finite sharp horizon.

| Wheel \(P\) | \(G=5\) | 8 | 11 | 14 | 17 |
|---:|---:|---:|---:|---:|---:|
| 15 | infinite | infinite | infinite | infinite | infinite |
| 105 | 32 | 36 | infinite | infinite | infinite |
| 1155 | 22 | 26 | 140 | infinite | infinite |
| 15015 | 21 | 26 | 74 | 133 | 133 |

Each finite entry is the **last equality length**, not the last cooling time. It applies as a necessary check on actual gaps whose primes exceed the wheel primes; graph witnesses need not be realizable by consecutive primes. For cap 5, adding the 7 guard first breaks equality at 33 right gaps. Adding the 11 then 13 guards advances the break to 23 then 22. These are losses from the sharp mod-3 bound, not exact maxima below it.

## Exact replay

```js
function extremal(G,P){
 const ok=r=>[3,5,7,11,13,17,19].filter(p=>P%p===0).every(p=>r%p);
 let layer=new Map(),seen=new Set();for(let r=0;r<P;r++){let s=(r+G)%P,t=(s+1)%P;if(ok(r)&&ok(s)&&ok(t))layer.set(t*G,[r,[G,1]]);}
 let last=[];
 for(;;){if(!layer.size)return {max:last[0][1].length,witness:last[0],levels:last.length};
  last=[...layer.values()];let key=[...layer.keys()].sort((a,b)=>a-b).join();if(seen.has(key))return {max:"infinity",sample:last[0]};seen.add(key);
  let n=new Map();for(const [k,[r,w]] of layer){const x=Math.floor(k/G),g=k%G+1;
   for(const j of [g-1,g+1])if(j>=1&&j<=G&&ok((x+j)%P))n.set(((x+j)%P)*G+j-1,[r,[...w,j]]);
  }layer=n;
 }
}
const A=[15,105,1155,15015].map(p=>[5,8,11,14,17].map(g=>extremal(g,p).max));
if(JSON.stringify(A)!=="[[\"infinity\",\"infinity\",\"infinity\",\"infinity\",\"infinity\"],[32,36,\"infinity\",\"infinity\",\"infinity\"],[22,26,140,\"infinity\",\"infinity\"],[21,26,74,133,133]]")throw Error(JSON.stringify(A));
```
