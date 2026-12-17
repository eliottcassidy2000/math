# The 24-tile diagram: parity raises the first real area defect, and one modular mask is sharp

The [unconstrained positive-integer threshold](https://github.com/eliottcassidy2000/math/blob/63b52e47a9c2465335bb4e3f8dbdaad1e04e7e56/research/mondrian-24-sharp-integer-area-perturbation-threshold.md) is 3,465 square units. If the published parity of **both width and half-height** is fixed, the sharp threshold is **7,920**. If in addition every **normalized** tile area (width times half-height) must agree with the published area mod four, the threshold rises to **9,216 raw area units** (4,608 normalized). At that latter threshold exactly one nonzero joint mod-four disagreement mask is possible: {11,12,13,16,18,21,22}. It is indeed one of the 141 inclusion-minimal masks in the [local mod-four contact model](https://github.com/eliottcassidy2000/math/blob/5837cbd70ecf281e27a4910784762c5f8ca8f616/research/mondrian-24-joint-two-bit-tile-fault-budgets.md). Thus fixing parity leaves all 141 binding read constraints in the local model, but a sharp geometric area budget leaves only one.

## No tile changes both sides at these budgets

Use the original full dimensions w,h. Fixing the width/half-height parities forces Δw∈2Z and Δh∈4Z on each edge. With both increments nonzero of the same sign, the smallest possible area error is at least 2h+4w−8, from shrinking both sides by the minimum increments (positive original sides are all much larger than 4). For this diagram its minimum is 16,872. The cut-flow identity Δw·Δh=0 from the unconstrained proof now shows that below 16,872 every tile changes at most one side.

With parity alone, the allowable axis moves are integer coordinates in units of 2 for the width and 4 for the full height. The first unpinned zero-boundary component under the cut-weight test appears at 2·3,960=7,920 in width and 4·3,465=13,860 in height. At 7,920 move both vertical coordinates {5376,7168} up by 2, keeping every other coordinate fixed. The only affected tiles are {19,21,23,24}. The moved coordinates keep their order, so extending the coordinate changes by a monotone piecewise-linear map gives a genuine tiling on the same diagram. This particular move does *not* preserve the normalized areas mod four.

## Adding the normalized area congruences

For width changes write the vertical coordinate increments as 2t. Then normalized area congruence requires t_v−t_u to be even on edges with odd half-height. For full-height changes write increments as 4t; it requires the same on edges with odd width. Each axis is a zero-boundary integer potential with weighted bounds on its differences and with a list of edges constrained to have even differences.

There are only two ways a nonzero potential can exist at a proposed raw area cap E:
- Some coordinate unit t is odd. Its odd support is a nonempty cut avoiding the boundaries. Edges crossing it may not be parity-constrained, and must tolerate a difference of one. Conversely, shifting this whole cut by one unit satisfies all bounds and congruences.
- Every t is even, but some is nonzero. Take its positive or negative support. Each crossing edge must tolerate a difference of two. Shifting the whole cut by two units suffices, since it then meets every congruence.

Hence check two weighted connectivity thresholds per axis, merging the two boundary vertices or marking both fixed. For the one-unit test, bind the edges whose weight exceeds E and all parity-constrained edges. For two units double the weights and omit the parity flags. The thresholds are:
```
                               odd support     nonzero even potential
vertical (width changes)            9216                      15840
horizontal (height changes)        16800                      27720
```
The last entry is a threshold of the **single-axis** test only, not a general disjointness claim above 16,872. The lower bound at 9,216 uses only the range where disjointness has already been proved.

At 9,216 the only free odd support in the vertical graph is the connected component {9408,11088,12663}. The horizontal graph admits no change there, and an everywhere-even vertical potential would cost at least 15,840. Thus every distinct layout at the threshold has exactly that odd support, and its joint mod-four mask is exactly the list of seven crossing tiles above. Moving those three coordinates by +2 realizes it; all widths stay positive, all heights are unchanged, and monotone piecewise-linear interpolation preserves the tiling. Tile 12 has full height 4,608, so its area error has magnitude 9,216; all other crossing heights are smaller. Their half-heights are even, verifying the normalized congruences. At every smaller error cap the 141 local binding rivals are geometrically unattainable in this stricter model. At the threshold exactly one of them is attainable. This is a result about the published diagram and fixed outside box, not a global minimum for Mondrian partitions.

The archive comparisons are [joint read masks](https://github.com/eliottcassidy2000/math/blob/5837cbd70ecf281e27a4910784762c5f8ca8f616/research/mondrian-24-joint-two-bit-tile-fault-budgets.md) versus geometric feasibility, [boundaries in positive contact uniqueness](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md) versus positive approximate feasibility, and [signed overlap charges in rounding](https://github.com/eliottcassidy2000/math/blob/bba8894e2a383989d72be138ef6875f130e1a200/research/mondrian-two-prime-rounding-superadditive-merged-gaps.md) versus orthogonal axis perturbations.

## Exact threshold replay

```js
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];

const w=V.map(([a,b])=>b-a),h=H.map(([a,b])=>b-a);
const vs=G=>[...new Set(G.flat())].sort((a,b)=>a-b);
function comps(G,W,P,E){
 const A=vs(G), d=new Map(A.map(t=>[t,t])), f=x=>d.get(x)===x?x:f(d.get(x));
 G.forEach(([a,b],i)=>{if(W[i]>E||P[i])d.set(f(a),f(b));});
 return [...new Set(A.map(f))].filter(z=>z!==f(A[0])&&z!==f(A.at(-1))).map(z=>A.filter(y=>f(y)===z));
}
function first(G,W,P){
 for(const t of [...new Set(W)].sort((a,b)=>a-b)){const C=comps(G,W,P,t);if(C.length)return [t,C];}
}
const Z=Array(24).fill(false);
const a=first(V,h.map(v=>2*v),Z),b=first(H,w.map(v=>4*v),Z);
const c=first(V,h.map(v=>2*v),h.map(v=>v%4!==0)),d=first(V,h.map(v=>4*v),Z);
const e=first(H,w.map(v=>4*v),w.map(v=>v%2!==0)),f=first(H,w.map(v=>8*v),Z);
if(String([a[0],b[0],c[0],d[0],e[0],f[0]])!=="7920,13860,9216,15840,16800,27720")throw "threshold";
if(Math.min(...w.map((v,i)=>4*v+2*h[i]-8))!==16872)throw "orthogonality cutoff";
if(JSON.stringify(c[1])!=="[[9408,11088,12663]]")throw "unique free cut";
const C=new Set(c[1][0]), changed=V.flatMap(([l,r],i)=>C.has(l)!==C.has(r)?[i+1]:[]);
if(String(changed)!=="11,12,13,16,18,21,22"||changed.some(i=>h[i-1]%4))throw "mask";
if(vs(V).some((v,i,A)=>i&&v+2*+C.has(v)<=A[i-1]+2*+C.has(A[i-1])))throw "coordinate order";
```
