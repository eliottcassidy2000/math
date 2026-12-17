# A second 24 inside the same Mondrian pattern: the first improvement of aspect

Use [Freeman Slaughter’s pinned coordinate certificate](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv). Write its primitive rectangle as 16128×6600, obtained by halving vertical coordinates, with tile area A=4435200. The published strict rectangle has integer scalings (a,b)=(1,2), width×height 16128×13200 and aspect distortion 336/275. Here distortion means larger side divided by smaller side. Keep this exact layout and allow independent positive integral scalings of its axes.

**A second, earned occurrence of 24.** The smallest area multiplier ab which improves on the published aspect distortion is **24**, uniquely at (a,b)=(3,8). That layout has sides 48384 and 52800, common area 106444800, and distortion 275/252. The two occurrences of 24 concern the same geometric witness, but this second one is a statement about affine rescaling, not a lower bound on the number of tiles. It does not follow from a group of order 24.

## Collision law and short proof of the first step

Let w_i be the distinct primitive horizontal widths and A/w_i the vertical heights. For positive a,b, the only obstruction to distinct nonsquare shapes is
```
a/b = A/(w_i w_j),  i≤j.
```
When i<j the dimensions coincide only after rotation; i=j is a square tile. For each fixed scale ratio the bad pairs form a matching, with at most one loop at a square tile: for fixed i the product determines w_j. This is the reflection w↦Ab/(aw) on widths in the single marked carrier. The integer copies are primitive in each axis, so obtaining integral geometry by arbitrary positive rational rescaling requires integer a,b as well; the width and height gcds are each one.

Strictly improving the published distortion means
```
75625/225792 < a/b < 1/2.
```
The lower endpoint is strictly above 1/3. Below product 24, a=1 gives no integer b, a=2 gives only b=5, and a=3 gives only b=7. Both 2/5 and 3/7 are forbidden: tiles (11,15) collide at the former, and tiles (10,16),(11,20),(12,23) at the latter. If a≥4 then b>2a forces ab≥36. The candidate 3/8 is legal by the exact pair-product test in the replay.

## Every scale, and the whole aspect frontier

There are **262** forbidden reduced ratios, arising from the 300 unordered width pairs with repetition: 228 ratios give one bad event, 30 give two, and 4 give three. The triple ratios are 4/7, 12/35, 3/7, 11/28. A further ratio, 275/672, is not a shape collision; it makes the *canvas* square. The corresponding scale pair (275,672) gives the original 4,435,200-square pattern. Thus this **same 24-piece pattern** does produce a square if the strictly rectangular condition on the canvas is lifted; the pictured 39- and 42-piece constructions are distinct examples, not minimum claims.

For each m, the number of legal oriented integer scales of area multiplier m is
```
τ(m) − Σ_(r/s forbidden in lowest terms) 1{m/(rs) is an integer square}.
```
Include 275/672 in the forbidden set if the outer canvas must be nonsquare. This works because a given reduced ratio requires (a,b)=(rk,sk). In the strict convention m=1 alone fails; m=2,3 work on the vertical axis, and all m≥4 work with (a,b)=(m,1). No horizontal-axis integer ratio greater than three is forbidden. This does not make every factorization of m legal.

Below is the complete strict-improvement frontier through the first square when both square and nonsquare canvases are admitted. Remove the final point for strictly rectangular canvases. A nonprimitive scale can never improve the frontier, since dividing by gcd(a,b) leaves distortion unchanged and reduces area.

```
multiplier, a, b, distortion numerator, denominator
2, 1, 2, 336, 275
24, 3, 8, 275, 252
36, 4, 9, 896, 825
65, 5, 13, 715, 672
119, 7, 17, 4704, 4675
297, 11, 27, 225, 224
624, 16, 39, 3584, 3575
1525, 25, 61, 672, 671
2822, 34, 83, 22848, 22825
4515, 43, 105, 1376, 1375
6604, 52, 127, 34944, 34925
9089, 61, 149, 40992, 40975
11970, 70, 171, 3136, 3135
15247, 79, 193, 53088, 53075
18920, 88, 215, 5376, 5375
22989, 97, 237, 21728, 21725
27454, 106, 259, 10176, 10175
32315, 115, 281, 15456, 15455
37572, 124, 303, 27776, 27775
43225, 133, 325, 89376, 89375
49274, 142, 347, 95425, 95424
184800, 275, 672, 1, 1
```

## Replay from the pinned 24 widths

```js
const widths=[768,1280,14080,1408,12672,1584,11088,1848,7700,1540,5775,1925,4200,1575,1920,6720,1680,3465,2688,1792,2240,5040,5376,8960],A=4435200,L=184800;
const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a;};
const G=new Map();
for(let i=0;i<24;i++)for(let j=i;j<24;j++){
 const n=widths[i]*widths[j],g=gcd(A,n),k=(A/g)+"/"+(n/g);
 if(!G.has(k))G.set(k,[]);
 G.get(k).push([i+1,j+1]);
}
const hist={};for(const A of G.values())hist[A.length]=(hist[A.length]??0)+1;
if(G.size!==262||JSON.stringify(hist)!=='{"1":228,"2":30,"3":4}'||
 G.has("3/8")||G.has("275/672")||G.get("2/5").join()!=="11,15"||G.get("3/7").length!==3)throw Error("ratio census");
const good=(a,b)=>{const d=gcd(a,b);return !G.has((a/d)+"/"+(b/d));};
const less=(a,b)=>BigInt(a[0])*BigInt(b[1])<BigInt(b[0])*BigInt(a[1]);
const B=Array(L+1);
for(let a=1;a<=L;a++)for(let b=1;b<=Math.floor(L/a);b++)if(gcd(a,b)===1&&good(a,b)){
 let x=672*a,y=275*b;if(x<y)[x,y]=[y,x];
 const m=a*b;if(!B[m]||less([x,y],B[m][0]))B[m]=[[x,y],a,b];
}
const out=[];let best=null;
for(let m=1;m<=L;m++)if(B[m]&&(!best||less(B[m][0],best[0]))){
 best=B[m];const [[x,y],a,b]=best,g=gcd(x,y);out.push([m,a,b,x/g,y/g]);
}
if(JSON.stringify(out)!=="[[2,1,2,336,275],[24,3,8,275,252],[36,4,9,896,825],[65,5,13,715,672],[119,7,17,4704,4675],[297,11,27,225,224],[624,16,39,3584,3575],[1525,25,61,672,671],[2822,34,83,22848,22825],[4515,43,105,1376,1375],[6604,52,127,34944,34925],[9089,61,149,40992,40975],[11970,70,171,3136,3135],[15247,79,193,53088,53075],[18920,88,215,5376,5375],[22989,97,237,21728,21725],[27454,106,259,10176,10175],[32315,115,281,15456,15455],[37572,124,303,27776,27775],[43225,133,325,89376,89375],[49274,142,347,95425,95424],[184800,275,672,1,1]]")throw Error("aspect frontier");
```
