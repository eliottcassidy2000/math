# Exponentially many inequivalent perfect Mondrian squares at every size n≥26

The [square strip ladder](https://github.com/eliottcassidy2000/math/blob/c19c9260e5178d199ef82169b0ed1d751acbcc0e/research/mondrian-perfect-squares-all-piece-counts-from-24.md) proves existence at each piece count from 24. In fact, up to Euclidean similarity, this single seed supplies **at least 2^(n−23)** perfect tilings for every n≥26 and at least two for n=25. At each fixed n≥26 in this family, all tilings can be realized in integer squares of *one common side length* (clear the two sets of denominators by an lcm). Rotations and reflections do not eat the exponential count.

## Two arithmetic ladders

Use the same [oriented seed](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv). Alternate full-height and full-width area-A strips. An insertion can be made on either parallel side. Side choices change placements but not rectangle sizes, canvas dimensions or the square-normalized collision test w_i w_j=W²/n.

There are two orientation words: vertical first and horizontal first. The source proves the vertical-first words work except at 25, and repairs 25 with a lone horizontal strip. We extend *that* choice as a separate alternating word for all later n. In the transposed coordinates for this second word, the proof is again the rational recurrence W←W(n+1)/n after each round with even starting n. The two new widths have the same 2-adic valuation v₂(W_new) and differ by the odd multiplier n+1. These valuations decrease strictly, eventually below every native integral width. In fact v₂(W)=−4 at n=34 in the first word and −8 in the transposed second word. At an even stage the product target has valuation 2v₂(W)−v₂(n) below any width product. At an odd stage only the latest width W/n could be paired with itself to give that valuation, but it misses W²/n. The finite check below finds no early failure in the transposed ladder and only the known first-vertical failure at 25.

## Unique peeling separates every word of placements

In the 24-piece seed there is no rectangle spanning either whole axis, by its exact dimensions. At any later stage there is exactly one spanning tile, the last strip. Inductively the old last strip spans the axis that is now extended, so stops spanning, and no other old tile can gain a spanning property. The argument is unchanged by square normalization or by putting an added strip on the opposite side. Reverse the operation: the unique spanning tile determines the deletion and its side, leaving a smaller rectangle. Iterate until the original seed remains, so both the axis sequence and every side choice are recoverable in the original oriented frame.

If two normalized squares are related by a similarity, divide by the side lengths to get a square isometry. It sends the canonical peeling sequence to the canonical peeling sequence. Independently normalize the surviving seed rectangles on their two axes. This process intertwines the restricted isometry with a dihedral isometry of the normalized seed, even if the axes were exchanged. The normalized seed has no nonidentity dihedral symmetry: all tiles are nonsquare and have distinct unordered shapes, so every tile would have to be preserved individually. A quarter-turn or reflection exchanging the axes cannot preserve a nonsquare axis-parallel tile. A half-turn forces all tile centers to coincide. An axis reflection forces all tiles to straddle one axis; then they must be stacked full-span in that coordinate to cover the square, and equal area makes them congruent. Therefore the restricted normalized isometry is identity, the ambient isometry cannot permute or reverse the side labels, and the two histories were the same. Each valid orientation word therefore has exactly 2^(n−24) inequivalent side choices, and the two words never collide. No assertion is made about completeness among all possible tilings or about contact-graph isomorphism.

## Early check

```js
const rows=[[1,0,0,768,11550],[2,768,0,1280,6930],[3,2048,0,14080,630],[4,2048,630,1408,6300],[5,3456,630,12672,700],[6,3456,1330,1584,5600],[7,5040,1330,11088,800],[8,5040,2130,1848,4800],[9,6888,2130,7700,1152],[10,14588,2130,1540,5760],[11,6888,3282,5775,1536],[12,12663,3282,1925,4608],[13,6888,4818,4200,2112],[14,11088,4818,1575,5632],[15,768,6930,1920,4620],[16,2688,6930,6720,1320],[17,9408,6930,1680,5280],[18,12663,7890,3465,2560],[19,2688,8250,2688,3300],[20,5376,8250,1792,4950],[21,7168,8250,2240,3960],[22,11088,10450,5040,1760],[23,0,11550,5376,1650],[24,7168,12210,8960,990]];
const gcd=(a,b)=>b?gcd(b,a%b):a;
const R=(a,b=1n)=>{const d=gcd(a,b);return [a/d,b/d]};
const mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]);
const div=(a,b)=>R(a[0]*b[1],a[1]*b[0]);
const add=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]);
const v2=a=>{const v=x=>{let s=0;while(x%2n===0n){s++;x/=2n;}return s};return v(a[0])-v(a[1]);};
for(const flip of [false,true]){
   let W=R(flip?13200n:16128n),H=R(flip?16128n:13200n),A=R(8870400n);
   let S=rows.map(row=>R(BigInt(row[flip?4:3]))),bad=[];
   for(let n=24;n<=34;n++){
      const target=div(mul(A,W),H).join();
      const collisions=[];
      if(new Set(S.map(x=>x.join())).size!==n)throw Error("repeated ordered width");
      for(let i=0;i<n;i++)for(let j=i;j<n;j++)if(mul(S[i],S[j]).join()===target)collisions.push([i+1,j+1]);
      if(collisions.length)bad.push([n,collisions]);
      if(n===34&&v2(W)!==(flip?-8:-4))throw Error("late valuation");
      if(n%2===0){const x=div(A,H);S.push(x);W=add(W,x);}
      else{S.push(W);H=add(H,div(A,W));}
   }
   if(JSON.stringify(bad)!==(flip?"[]":"[[25,[[13,19],[16,17],[21,22]]]]"))throw Error("early stage");
}
```
