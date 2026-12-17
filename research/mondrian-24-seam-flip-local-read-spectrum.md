# After the 8–17 contact appears, the first Mondrian read bank switches triples

The [common-forest compression](https://github.com/eliottcassidy2000/math/blob/f87f25f0793063659dfacd23d5cc5ba448048069/research/mondrian-24-common-forest-certificates-and-twenty-four-mechanisms.md) uses one tile label on both axes of the published chart. [The contact-flip family](https://github.com/eliottcassidy2000/math/blob/b840db3753809c67e214c7b4463ef12dda8244eb/research/mondrian-24-area-threshold-all-mark-moduli-and-contact-flip.md) supplies four nearby *diagrams*, not four equal-area tilings. Here is the exact local test for each new diagram, with max error measured relative to **its own** tile areas.

Take 2688≤d≤4199, and shift by +d a nonempty suffix of (2048,3456,5040,6888) in the width coordinates. Keep all heights. These are the four valid shifted boxes with the new 8–17 contact and lost 13–16 contact. Now fix the new labeled diagram and test positive integer moves with raw area error cap E measured per tile against this new reference. In the entire range
```
0 ≤ E < 6311−d
```
the results are identical for all four suffixes:

| Caps in the stated range | Live side changes | Clean / one erasure / one wrong, fixed |
|---|---|---|
| E<5775−d | none | 0 / 0 / 0 |
| 5775−d≤E<3465 | horizontal coordinate 4818, labels {11,13,14} | 1 / 2 / 3 |
| E≥3465 (exists only for d≤2845) | horizontal coordinates 4818 and 7890, disjoint label triples {11,13,14} and {10,12,18} | 2 / 4 / 6 |

The former first triple at coordinate 7890 becomes a second independent triple, or drops out entirely of this certified cap range. There is **no common-forest sharing between axes** in the new safe neighborhood, because width reads carry no information about rivals there. At d=4096 the first area error is 1679 and the whole certified range ends at E=2214. Against the published equal-area reference the first change was at E=3465, on the other triple. These different error origins must not be mixed.

## Proof and replay

For any new valid reference, differences of width potentials and height flows still have dot product zero. If both sides of an individual tile move with the same nonzero sign, its area error is at least its current width plus current height minus one. The smallest such sum in each new reference is tile 13 with width 4200−d and height 2112, giving 6311−d. Below this cap every tile changes on at most one axis.

For width changes the graph of labels and the opposite-side weights (heights) do not change. The first free width component is still at 3960, above all the safe caps. For height changes, contract every edge whose new width exceeds E, merging the two terminals. The replay below checks all clipped graphs at their only possible change points (opposite-side widths). In the middle interval this leaves one free vertex with its three parallel labeled edges to the terminal component; in the last interval two free vertices have separate three-edge stars, with no edge between them. A fixed bank must hit every live triple in 1, 2 or 3 places for the respective fault guarantees, and those hit counts suffice. A one-unit horizontal movement at either free vertex realizes the corresponding triple alone: the old height-coordinate separations exceed one, so the new named contacts are preserved by a monotone piecewise-linear change of the height axis. This also proves the claimed sharp first error on each shifted diagram; no inference at E≥6311−d is made.

Archive connections: [common forests](https://github.com/eliottcassidy2000/math/blob/f87f25f0793063659dfacd23d5cc5ba448048069/research/mondrian-24-common-forest-certificates-and-twenty-four-mechanisms.md) need a nontrivial rank on both axes before sharing can matter; [turning one fixed contact into four changed charts](https://github.com/eliottcassidy2000/math/blob/ad519f26447479f9851df3d6a739f52a17c0cbf5/research/mondrian-24-authentic-residue-exact-contact-cutoff-2688.md) separates tile-to-segment incidence from ordered adjacency; and [nearby rival cut spectra](https://github.com/eliottcassidy2000/math/blob/6f659512e4fc5a44f1088f74d6f04a55b87a15bf/research/mondrian-geometric-read-budgets-by-two-cut-graphs.md) convert the topology of the live graph into a fault budget, not an area minimum across diagrams.

```js
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];

const h=H.map(([a,b])=>b-a);
function clipped(G,W,E){
 const A=[...new Set(G.flat())].sort((a,b)=>a-b),D=new Map(A.map(x=>[x,x]));
 const f=x=>D.get(x)===x?x:f(D.get(x));D.set(A.at(-1),A[0]);
 G.forEach(([a,b],i)=>{if(W[i]>E)D.set(f(a),f(b));});
 return G.flatMap(([a,b],i)=>f(a)===f(b)?[]:[i+1]);
}
const facets=[[6888],[5040,6888],[3456,5040,6888],[2048,3456,5040,6888]];
for(const S of facets)for(let d=2688;d<=4199;d++){
 const X=V.map(e=>e.map(x=>x+(S.includes(x)?d:0))), w=X.map(([l,r])=>r-l);
 const cap=Math.min(...w.map((s,i)=>s+h[i]-1));
 if(cap!==6311-d||clipped(X,h,cap-1).length)throw "vertical cap";
 for(const E of new Set([0,...w,cap-1]))if(E<cap){
  const target=E<5775-d?[]:E<3465?[11,13,14]:[10,11,12,13,14,18];
  if(String(clipped(H,w,E))!==String(target))throw [d,E,target];
 }
}
```
