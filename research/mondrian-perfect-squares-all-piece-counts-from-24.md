# Perfect Mondrian squares at every piece count from 24 onward

Start with [Slaughter’s pinned 24-piece coordinate certificate](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv) and [Hadamard’s alternating-strip rectangle ladder](https://github.com/eliottcassidy2000/each-problem/blob/b343736c7c911f3d03e0dc734b3622371cee357b/mondrian/strict-rectangle-all-counts-from-24-and-forbidden-affine-ratios.md). The new observation is that **every stage can be normalized all the way to a square**, except the particular 25-stage obtained by adding the vertical strip first. That exceptional count is repaired simply by adding a horizontal strip instead.

Consequently **every integer n≥24 admits a square tiled by n pairwise noncongruent nonsquare equal-area integer rectangles**. The bound excluding nontrivial piece counts 2 through 23 is the separate upstream computer-assisted graph-search result, not part of this construction proof and not claimed to be formalized here. We make no global canvas-area claim.

## The square collision check

On any rational rectangle of width W, height H, and n tiles of common area A, square normalization sends each width w to w/W and each height A/w to A/(wH). Starting with distinct ordered widths, a putative square tile or rotated duplicate then exists exactly if for two widths with repetition
```
w_i w_j = A W/H = W²/n .
```
A uniform scaling after this normalization clears rational denominators, without changing shape distinction. In particular there is no requirement that the intermediate rational rectangle already have its target aspect ratio.

## A 2-adic obstruction to collisions at all late stages

At the start of round j let n=24+2j and the outer dimensions be W_j,H_j. The vertical strip has width A/H_j and the subsequent horizontal strip has width W_(j+1), with
```
W_(j+1) = W_j·(n+1)/n .
```
The vertical strip width is W_(j+1)/(n+1), so those two new widths have the same 2-adic valuation and are distinct. The round-to-round width valuations strictly decrease because n is even and n+1 is odd. For j=0 through 5, v₂(W_j)=8,5,4,2,1,−4. All starting native widths are integers, and every earlier strip pair has strictly larger valuation than the newest pair.

At an even stage n≥34 the least valuation of a retained width is therefore v₂(W) (attained by the last pair), whereas v₂(W²/n)=2v₂(W)−v₂(n)<2v₂(W). No product of two widths can have that valuation. At an odd stage n≥35 the newest vertical strip, of width W/n, is the **unique** width with least valuation v₂(W). Equality of valuations in the square collision equation could therefore only use this one width twice. But (W/n)²≠W²/n. This proves late-stage square admissibility. The widths also remain distinct: within a pair they differ by the odd factor n+1>1, cross-round valuations differ, and late widths have negative valuation while starting widths are integral. The finite early check below supplies distinctness for the first five rounds.

## Early stages and the exceptional first step

The source widths and exact rational strip recurrence verify square admissibility at n=24 and all n=26,…,33. At n=25 the usual first vertical strip gives the three rotated pairs (13,19), (16,17), (21,22) after square normalization. Use instead a **horizontal** strip of height A/W₀=550, giving rectangle 16128×13750. The square scaling (x,y)↦(6875 x,8064 y) gives an exact integer 25-piece square of side **110880000**. The replay below verifies that none of its width products hits the target, including a width paired with itself. This standalone 25-stage is used only at that count; the infinite ladder for later counts remains unchanged.

```js
const widths=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960].map(BigInt),g=(a,b)=>b?g(b,a%b):a;
const R=(a,b=1n)=>{const z=g(a,b);return[a/z,b/z];};
const plus=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]);
const mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]);
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const A=R(8870400n),w0=R(16128n),h0=R(13200n);
function check(S,W,H){
 const pairs=[],target=div(mul(A,W),H);
 for(let i=0;i<S.length;i++)for(let j=i;j<S.length;j++){
  if(i<j&&eq(S[i],S[j]))throw Error("oriented collision");
  if(eq(mul(S[i],S[j]),target))pairs.push([i+1,j+1]);
 }
 return pairs;
}
let W=w0,H=h0,S=widths.map(x=>R(x)),exception=[];
for(let n=24;n<=34;n++){
 const pairs=check(S,W,H);if(pairs.length)exception.push([n,pairs]);
 if(n%2===0){const v=div(A,H);S.push(v);W=plus(W,v);}
 else{S.push(W);H=plus(H,div(A,W));}
}
if(JSON.stringify(exception)!=="[[25,[[13,19],[16,17],[21,22]]]]")throw Error("early square census");
if(check(widths.map(x=>R(x)).concat([w0]),w0,plus(h0,div(A,w0))).length)throw Error("horizontal 25");
if(16128n*6875n!==110880000n||13750n*8064n!==110880000n)throw Error("25-side");
```

This is a constructive theorem for square **piece counts**, stronger than a strictly rectangular spectrum and compatible with much smaller canvases at particular counts.
