# Geometric tile-read budgets below the two-axis area threshold

Fix the [published box and 24-piece contact layout](https://github.com/eliottcassidy2000/math/blob/ef4582a32e9442e3a4e96e52f6cef0f93bc70027/research/mondrian-24-sharp-integer-area-perturbation-threshold.md). A tile read gives its exact integer width and **full** height. Only positive integer layouts with maximum full-area error at most E are rival worlds. This is not the [mod-four report census](https://github.com/eliottcassidy2000/abstract-structures/blob/13a13cf7530bb171e61fe7de2fb6e2dbab0b98af/research/mondrian-24-joint-two-bit-certification-exact-fault-banks.md): the prior and the alphabet have both changed. The earlier 6,930 parity number meant full-width/full-height parity; the original congruence read model uses **half-height** parity and [has threshold 7,920](https://github.com/eliottcassidy2000/math/blob/af9ab66cdd744c8e2d6dfbb3abb21c5c34832e23/research/mondrian-24-same-parity-area-threshold-and-realizable-mod-four-mask.md).

| E | Clean | One erasure | One wrong |
|---:|---:|---:|---:|
| 3465 | 1 | 2 | 3 |
| 3960 | 2 | 4 | 6 |
| 4200 | 2 | 4 | 7 |
| 5040 | 6 | 9 | 15 |
| 5632 | 8 | 11 | 18 |
| 5986 | 9 | 12 | 19 |

At E=5986, there are 27,115 layouts including the original, projecting to 4,086 nonzero support masks, with 92 minimal. All tiles **6–24** form the unique optimal one-wrong bank. There are 42 optimal one-erasure banks and 5,818 clean banks. At the same area cap, imposing merely even full heights (not parity of half-heights) leaves 8,703 layouts and changes the budgets to **9 / 10 / 17**. The all-integer and even-height variants are stated separately because a one-unit real geometric move need not preserve the normalization convention.

## Exhaustive reduction

For E<5987, orthogonality as in the linked proof forces the two axes to change on disjoint tile sets. For each graph edge i, bound the absolute coordinate-shift difference by floor(E/s_i), with s_i its original opposite side length. Path length from either boundary, with these edge lengths, bounds each coordinate shift. Enumerate bounded integer shift vectors for each axis and retain only the vectors satisfying every edge constraint. Then combine vectors only when their support masks are disjoint. At E=5986 the axis lists have lengths 8,703 and 225. The maximum absolute coordinate shifts are four and two respectively, smaller than half the minimum gap between consecutive lines on either axis, so every retained pair is an actual tiling: the two order-preserving axis reparameterizations carry the original rectangles to it. No additional non-overlap approximation is needed.

The following replay constructs both lists using full-coordinate V,H from the linked contact graph note:
```js
const w=V.map(([a,b])=>b-a),h=H.map(([a,b])=>b-a),E=5986;
function make(G,s){
 const vs=[...new Set(G.flat())].sort((a,b)=>a-b);
 const ed=G.map(([a,b])=>[vs.indexOf(a),vs.indexOf(b)]);
 const d=vs.map((_,i)=>i===0||i===vs.length-1?0:1e9),k=s.map(x=>Math.floor(E/x));
 for(let t=0;t<vs.length;t++)ed.forEach(([a,b],i)=>{d[a]=Math.min(d[a],d[b]+k[i]);d[b]=Math.min(d[b],d[a]+k[i]);});
 const out=[];
 function fill(a){
  if(a.length===d.length){
   const v=ed.map(([i,j])=>a[j]-a[i]);let mask=0,cost=0,even=true;
   for(let i=0;i<v.length;i++){if(Math.abs(v[i])>k[i])return;if(v[i])mask|=1<<i; if(v[i]%2)even=false;cost=Math.max(cost,Math.abs(v[i])*s[i]);}
   out.push({mask,cost,even});return;
  }
  const r=d[a.length];for(let x=-r;x<=r;x++)fill([...a,x]);
 }
 fill([]);return out;
}
const X=make(V,h),Y=make(H,w);
if(X.length!==8703||Y.length!==225)throw Error("axis counts");
function masks(cap,evenHeight){
 const S=new Set;let n=0;
 for(const a of X)if(a.cost<=cap)for(const b of Y)if(b.cost<=cap&&(!evenHeight||b.even)&&!(a.mask&b.mask)){
  n++;if(a.mask|b.mask)S.add(a.mask|b.mask);
 }
 return {n,S};
}
```
The usual hitting search on inclusion-minimal masks with multiplicities 1,2,3 gives the table; a deficient mask branches on its unselected tiles. Archive parallels: [finite Mondrian fault banks](https://github.com/eliottcassidy2000/abstract-structures/blob/13a13cf7530bb171e61fe7de2fb6e2dbab0b98af/research/mondrian-24-joint-two-bit-certification-exact-fault-banks.md), [the dual sweep geometry](https://github.com/eliottcassidy2000/abstract-structures/blob/7b6ffac630c988ac7d1ae7d99db928584c950425/research/mondrian-dual-sweep-entropy-pythagoras-golden-bridge.md), and [first-bit versus higher-lift conditioning](https://github.com/eliottcassidy2000/math/blob/58e0ed23550d98ae4a0331270537fa30ad297eca/research/ramanujan-mondrian-24-mod4-certification-by-lift-depth.md).
