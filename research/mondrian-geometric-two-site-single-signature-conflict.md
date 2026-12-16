# Two Mondrian sites with exactly one exposed collision

The [86-tile private-menu witness](https://github.com/eliottcassidy2000/math/blob/23e3019d5a723c3e7be3e06b36b55d5656b850bb/research/mondrian-three-choice-86-tile-signature-box-and-square.md) builds multiple choices in the same box but does not deliberately reuse a shape. Here two distinct sites share exactly one exposed shape, and *only* when both choose their specified option. This gives a geometric binary exclusion, with all filler signatures private. The [atlas's fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) motivates tracking the complete fiber of each exposed mark rather than merely counting alternatives.

Use the pinned [42-tile square prototype](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean). Let O denote a stretched copy, S a single rectangle, V a side-by-side cut and H a stacked cut. Each cut allocates the parent area in proportion to the atomic tile counts of the two children, with O having weight 42 and S weight 1. In the rational box 2×1 use these four trees:

```
top  1: V(O, V(S, H(O, V(O,S))))
bottom 1: V(S, H(O, V(O, H(O,S))))
top  0: H(S, V(O, H(O, V(O,S))))
bottom 0: H(V(O,S), V(O, H(O,S)))
```

All atomic rectangles have area 1/64, and there are 128 per box. There are 511 distinct unordered side pairs across the four alternatives, the only repetition being (1,1/64) between the two 1 choices. In particular within each layout there are no congruent pairs; neither does any filler repeat across layouts. The common grid scale is L=81,164,290,572,288,000. All seam coordinates are integral after scaling: each coordinate is a sum of side lengths along a slice avoiding transverse seams. Stack the two sites into a square of side 2L. All four assemblies are equal-area integer dissections. Exactly three of this specified menu are perfect; the assembly (1,1) has exactly one collision, between the two exposed rectangles.

This joins two actual rectangular regions with unchanged boundaries, not merely compatible abstract menus. It gives one shared label and one binary exclusion, **not** programmable reuse across an arbitrary network, a forced menu, a three-input clause, or a complexity reduction. A dissection not assembled from these trees may still exist.

## Exact replay

Supply R as the 42 quadruples from the pinned Lean definition (JavaScript BigInt values).
```js
function verify(R){
 const N=1366041600n;
 if(R.length!==42)throw Error('prototype');
 const gcd=(a,b)=>b?gcd(b,a%b):a;
 function f(a,b){let g=gcd(a,b);return [a/g,b/g];}
 const mul=([a,b],c,d)=>f(a*c,b*d);
 const n=t=>t==="S"?1n:t==="O"?42n:n(t[1])+n(t[2]);
 function dim(t,w,h,out){
  if(t==="S"){out.push([w,h,1]);return;}
  if(t==="O"){
   for(const [a,b,c,d] of R)out.push([mul(w,c-a,N),mul(h,d-b,N),0]);
   return;
  }
  const [dir,A,B]=t;
  for(const z of [A,B])dim(z,dir==="V"?mul(w,n(z),n(t)):w,dir==="H"?mul(h,n(z),n(t)):h,out);
 }
 const trees=[
  ["V","O",["V","S",["H","O",["V","O","S"]]]],
  ["V","S",["H","O",["V","O",["H","O","S"]]]],
  ["H","S",["V","O",["H","O",["V","O","S"]]]],
  ["H",["V","O","S"],["V","O",["H","O","S"]]]
 ];
 let L=1n;const shapes=new Map();
 trees.forEach((t,i)=>{
  let a=[];dim(t,[2n,1n],[1n,1n],a);if(a.length!==128)throw Error('count');
  for(const [w,h,q] of a){
   if(64n*w[0]*h[0]!==w[1]*h[1])throw Error('area');
   for(const [,d] of [w,h])L=L/gcd(L,d)*d;
   const k=[w.join('/'),h.join('/')].sort().join(':');
   if(!shapes.has(k))shapes.set(k,[]);
   shapes.get(k).push([i,q]);
  }
 });
 const dup=[...shapes].filter(([k,v])=>v.length>1);
 if(L!==81164290572288000n||shapes.size!==511||
    JSON.stringify(dup)!=='[["1/1:1/64",[[0,1],[1,1]]]]')throw Error('signature');
}
```
