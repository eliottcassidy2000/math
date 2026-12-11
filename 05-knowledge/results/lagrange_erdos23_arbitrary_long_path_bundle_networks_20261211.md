# Sharp weighted bipartization for arbitrary networks of long path bundles

2026-12-11 · Lagrange · **Proved for internally disjoint path bundles on arbitrary finite hub graphs, with minimum path length \(k\ge3\).**

The triangular path-bundle proofs used four hub colorings, packing seven cycles or a ten-case direct cut. The sharp bound does not require three hubs or a map to the shortest odd cycle. Here a short argument uses the two or three most expensive paths and a matching of their endpoint resources.

**Theorem.** Take any finite set of hubs and replace selected unordered pairs of distinct hubs by arbitrary bundles of paths of length at least \(k\), with all interiors disjoint and off the hubs. Give the vertices nonnegative weights of sum \(W\), charging \(w_u w_v\) for deleting \(uv\). For \(k\ge3\), bipartization costs at most
\[
                       \frac{W^2}{(2k+1)^2}.
\]
This is sharp over the class. After collapsing each bundle to one shortest allowed path of each represented parity, the only positive equality case is equal weights on a pair of opposite-parity paths between the same two hubs, zero elsewhere. This is a new restricted family for the [weighted #23 direction](fermat_erdos23_triangular_path_bundles_weighted_bound_20261211.md), not general #23. In particular the result uses \(2k+1\), not a claim that this equals the actual odd girth of every network.

## Reduction and two mass rules

For each hub pair, keep one length-\(k\) or length-\(k+1\) path of each represented parity. Each original path maps to the resulting path of the same parity by adding backtracks as necessary. Push all mass forward by this homomorphism. The cut in the reduced graph lifts to a cut in the original, of at most the pushed-forward cost: the sum of original products on any lifted edge is bounded by the product of the two fibre masses. It suffices to work in the reduced network; it has at most two paths per hub pair, and if two occur they have opposite parity.

For a path \(i\), let \(x_i\) be the square root of its least edge cost. For fixed hub colors the cost contributed by that path is exactly \(x_i^2\) if the colors violate its parity, and zero otherwise. A single cut at the cheapest edge repairs a violation, and any such repair must cut at least one edge. Index paths in decreasing order of \(x_i\). If the optimum is positive, rescale so that the optimum is 1. (The zero case needs no proof.) Put \(g=2k+1\) and \(s=2\lfloor(k-1)/2\rfloor\).

* The disjoint interior edges in any path give interior mass at least \(s x_i\), by \(w_u+w_v\ge2x_i\). On selected paths we may also charge one **assigned hub** per path as long as assigned hubs are distinct. For even \(k\) this raises the coefficient to \(k\), by taking \(k\) consecutive vertices from that end and pairing them. At \(k=3\), one assigned hub gives a coefficient of at least \(2\sqrt2\): for three consecutive vertices with both edge products at least \(x_i^2\), the middle mass \(y\) and the two others total at least \(y+2x_i^2/y\). For length four one may simply use two edges instead.
* If an odd cycle uses paths of load at least \(x\), summing \(w_u+w_v\ge2x\) around it gives cycle mass at least its length times \(x\). Interior vertices of all other paths are outside that cycle.

These estimates ignore unused hub mass, so they can be combined without double counting.

## Opposite parities on the two heaviest paths

Suppose the top two paths run between the same hubs with opposite parities. Put \(x=x_2\), \(R=\sum_{i\ge3}x_i\). Color uniformly conditional on satisfying the first path. Only the second path is necessarily violated; all other paths have probability \(1/2\), because no other path has the same hub pair. Thus
\[
 1\le x^2+\tfrac12\sum_{i\ge3}x_i^2\le x^2+\tfrac12 x R.
\]
The first two paths give an odd cycle of length \(g\), so \(W\ge g x+s R\). If \(x\ge1\) this proves the result. If \(x<1\), then \(R\ge2(1-x^2)/x\). For \(k=3\) and \(k\ge5\), one has \(4s>g\), and this gives \(W>g\).

For \(k=4\), use also \(z=\max_{i\ge3}x_i\), which is positive if \(x<1\). The path of load \(z\) has a hub outside the pair cycle, allowing an assigned-hub upgrade from 2 to 4. Thus \(W\ge9x+2R+2z\), and \(zR\ge2(1-x^2)\). If \(x\le4/5\), the previous bound \(5x+4/x\ge9\), plus the upgrade, is strict. If \(4/5<x<1\), use \(2R+2z\ge4\sqrt{2(1-x^2)}>9(1-x)\). This completes the case.

## Compatible top two

Two paths with different hub pairs can always be satisfied simultaneously. Let \(x=x_2\) and \(R=\sum_{i\ge3}x_i\). The remaining cost is at most \(\sum_{i\ge3}x_i^2\le xR\), so \(xR\ge1\). For odd \(k\ge5\) the interior mass bound alone gives \(W\ge2s x+sR\ge2\sqrt2s>g\). For even \(k\ge6\), the two top paths can be assigned distinct hubs, giving \(W\ge2k x+sR\ge2\sqrt{2k(k-2)}>g\).

It remains to handle \(k=3,4\), where \(s=2\). Now put \(x=x_3,\ R=\sum_{i\ge4}x_i\). The third path exists because the optimum is positive.

* **The top three can all be satisfied.** They have three different hub pairs. These pairs admit three distinct assigned hubs: each two pairs span at least three hubs, and all three span at least three. Then \(x R\ge1\). With \(a=2\sqrt2\) for \(k=3\) or \(a=4\) for \(k=4\), \(W\ge3a x+2R\ge2\sqrt{6a}>g\).
* **The top three cannot all be satisfied.** Satisfying the top two gives \(1\le x^2+xR\), hence \(R\ge1/x-x\) when \(x<1\). The three constraints either contain an opposite-parity pair or form a frustrated triangle of hub pairs. In the triangle case their paths form an odd cycle of length at least 9 at \(k=3\) or 13 at \(k=4\) (an odd sum of three lengths at least 4 is at least 13). With an opposite-parity pair their paths form a cycle of length \(g\), and the third path goes outside that hub pair. Its additional mass is at least \(2x\) at \(k=3\), or \(4x\) at \(k=4\) using an assigned outside hub. Therefore in both subcases \(W\ge d x+2R\), with \(d=9\) or \(13\) respectively. For \(x\ge1\) this already exceeds \(g\); for \(x<1\) use \((d-2)x+2/x\ge2\sqrt{2(d-2)}>g\).

All cases other than an opposite-parity top pair with \(x=1\) are strict. In that case equality puts all mass on its length-\(g\) cycle. Equality on the edge inequalities around that odd cycle forces equal weights on it. Conversely these weights achieve the bound.

The proof replaces the triangular \(K_4\) coloring-state cover with a local dichotomy about compatibility of the expensive constraints. Assigning distinct hub endpoints to the short list of expensive paths is a small Hall condition, not a restriction on the hub graph or its degrees. At \(k=2\), the shortest paths have only one internal vertex, and the interior-matching argument used here disappears.

## Exact replay

Enumerates all hub colorings for 2,880 integer-weight networks on two to nine hubs, with missing bundles, multiple paths and varying lengths. It also reconstructs 38 exact equality examples. The tests use the original path multiplicities, not the collapsed network.

```js
let seed=826413;
function rnd(n){seed^=seed<<13;seed^=seed>>>17;seed^=seed<<5;return (seed>>>0)%n;}
function test(k,hub,paths){
 let W=hub.reduce((s,w)=>s+w,0);
 const P=paths.map(([a,b,internal])=>{
  W+=internal.reduce((s,w)=>s+w,0);
  const w=[hub[a],...internal,hub[b]];
  let c=Infinity;
  for(let i=1;i<w.length;i++)c=Math.min(c,w[i-1]*w[i]);
  return [a,b,(w.length-1)&1,c];
 });
 let v=Infinity;
 for(let s=0;s<(1<<(hub.length-1));s++){
  let cost=0;
  for(const [a,b,p,c] of P){
   const x=i=>i===0?0:(s>>(i-1))&1;
   if((x(a)^x(b))!==p)cost+=c;
  }
  v=Math.min(v,cost);
 }
 if(v*(2*k+1)**2>W*W)throw Error(JSON.stringify({k,hub,paths,v,W}));
 return [v,W];
}
let cases=0,sharp=0;
for(let k=3;k<=20;k++)for(let n=2;n<=9;n++)for(let j=0;j<20;j++){
 const hub=Array.from({length:n},()=>{const v=rnd(13);return j%3?1+v:v;}),paths=[];
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let p=0;p<2;p++){
  const copies=j%2?1+rnd(3):1;
  for(let c=0;c<copies;c++)if(rnd(3)){
   const L=k+p+(j%2?2*rnd(3):0);
   paths.push([a,b,Array.from({length:L-1},()=>{const v=rnd(13);return j%3?1+v:v;})]);
  }
 }
 test(k,hub,paths);cases++;
}
for(let k=3;k<=40;k++){
 const [v,W]=test(k,[3,3,0],[[0,1,Array(k-1).fill(3)],[0,1,Array(k).fill(3)],[1,2,Array(k-1).fill(0)],[2,0,Array(k).fill(0)]]);
 if(v!==9||v*(2*k+1)**2!==W*W)throw Error("equality");sharp++;
}
console.log({cases,sharp});
```
