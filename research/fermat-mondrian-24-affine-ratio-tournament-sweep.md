
# The 24-piece Mondrian: exact affine collision and tournament sweep

I independently checked the [published coordinates](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv): all 24 areas are 8,870,400; every one of the 156 coordinate cells is covered exactly once; the 24 unordered shapes are distinct and nonsquare. The [minimum-piece claim](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/minimality/README.md) uses the upstream exhaustive graph search through 23, not the Lean proof of the witness. I did not rerun that search. The 39- and 42-piece images concern square canvases, not this nonsquare witness.

## Why the collision ratios are products

In the primitive layout (16,128 by 6,600) every tile has area A=4,435,200 and distinct width w_i, so h_i=A/w_i. Stretch the horizontal axis by a>0 and the vertical axis by b>0, and write r=b/a. The signed log-aspect of tile i is log(w_i²/A)−log r. Taking the absolute value forgets the rotation of that tile. Two distinct tiles are congruent up to rotation exactly at r=w_i w_j/A. A square tile is the diagonal case i=j. The canvas itself is square at r=672/275, a separate condition.

Thus only the finite set of forbidden ratios below matters. It does not come from group order, and an arbitrary ratio chosen away from these thresholds is not a new combinatorial type.

- There are 240 distinct pair-collision ratios from the 276 pairs, and 24 square-tile ratios, two of them already in the pair list. Total: **262 forbidden ratios** for tiles. Including the separate square-canvas ratio gives 263 for strictly rectangular canvases.
- The pair ratios comprise 208 singles, 28 doubles, and four triples. The triples are 7/4, 35/12, 7/3, 28/11. At 7/4, for example, precisely (8,13), (10,22), (18,21) become congruent pairs.
- The two ratios at which a square appears alongside a congruent pair are 7/11 (tile 17; pair 14,20) and 112/11 (tile 16; pair 22,24).
- For pure integer vertical stretching starting from the primitive layout, exactly 1,5,7,11,12,16,22 are forbidden. For pure integer horizontal stretching only 1,2,3 are forbidden. Those lists include the square-tile rule, and the rectangular-canvas rule removes no additional pure integer stretch. Since both axes have gcd 1 in the primitive coordinates, an integral affine copy has positive integer axis factors. Area product 1 fails, and at product 2 only the vertical double works.
- At r=672/275 the tiles are still distinct and nonsquare. The least axis multipliers giving a square are (275,672), hence side 4,435,200. This is a minimum within the fixed affine layout, not a bound on all Mondrian squares.

## A tournament dictionary that preserves the seam

Orient each pair from smaller to larger sorted aspect imbalance |log(w_i²/A)−log r|. Away from a pair tie this is a labelled transitive tournament. Each pair flips exactly once as r increases, at its product level. Equal product levels are matchings because the widths are distinct: w_i w_j=w_i w_k forces j=k. At a simultaneous event the flips are disjoint adjacent swaps in the ranking. There are exactly **241 distinct labelled rankings** as r sweeps, from ascending to descending widths. Each individual tournament becomes the same transitive class if you forget labels. The entire path, its simultaneous flips, and the two square/coincidence overlaps are lost by that quotient. This is an exact dictionary for one-parameter sorting, not a representation of arbitrary tournament orientations or a complexity reduction.

The physical tiling has no nonidentity Euclidean symmetry: each tile must be taken to itself by noncongruence, and the first tile center is neither the canvas center nor on either canvas midline. The 24 tile labels therefore do *not* carry a natural regular action by a geometric group of order 24.

## Replay (Node or browser console)

```js
const rows = "id,x,y,width,height\r\n1,0,0,768,11550\r\n2,768,0,1280,6930\r\n3,2048,0,14080,630\r\n4,2048,630,1408,6300\r\n5,3456,630,12672,700\r\n6,3456,1330,1584,5600\r\n7,5040,1330,11088,800\r\n8,5040,2130,1848,4800\r\n9,6888,2130,7700,1152\r\n10,14588,2130,1540,5760\r\n11,6888,3282,5775,1536\r\n12,12663,3282,1925,4608\r\n13,6888,4818,4200,2112\r\n14,11088,4818,1575,5632\r\n15,768,6930,1920,4620\r\n16,2688,6930,6720,1320\r\n17,9408,6930,1680,5280\r\n18,12663,7890,3465,2560\r\n19,2688,8250,2688,3300\r\n20,5376,8250,1792,4950\r\n21,7168,8250,2240,3960\r\n22,11088,10450,5040,1760\r\n23,0,11550,5376,1650\r\n24,7168,12210,8960,990";
const T=rows.trim().split(/\r?\n/).slice(1).map(s=>s.split(",").map(Number));
const W=16128,H=13200,A=4435200;
const eq=(b)=>{if(!b)throw Error("certificate mismatch");};
eq(T.length===24 && T.length*2*A===W*H && W!==H);
eq(T.every(([i,x,y,w,h],j)=>i===j+1&&w>0&&h>0&&x>=0&&y>=0&&x+w<=W&&y+h<=H&&w*h===2*A&&w!==h));
eq(new Set(T.map(([,x,y,w,h])=>[Math.min(w,h),Math.max(w,h)].join())).size===24);
const X=[...new Set(T.flatMap(([,x,y,w,h])=>[x,x+w]))].sort((a,b)=>a-b);
const Y=[...new Set(T.flatMap(([,x,y,w,h])=>[y,y+h]))].sort((a,b)=>a-b);
eq(X.length===14&&Y.length===13&&X[0]===0&&X.at(-1)===W&&Y[0]===0&&Y.at(-1)===H);
for(let a=1;a<X.length;a++)for(let b=1;b<Y.length;b++)
 eq(T.filter(([,x,y,w,h])=>x<=X[a-1]&&X[a]<=x+w&&y<=Y[b-1]&&Y[b]<=y+h).length===1);
const gcd=(a,b)=>b?gcd(b,a%b):a;
eq(T.every(([,x,y,w,h])=>y%2===0&&h%2===0));
eq(T.map(t=>t[3]).reduce(gcd)===1&&T.map(t=>t[4]/2).reduce(gcd)===1);
const F=new Map();
for(let i=0;i<T.length;i++)for(let j=i;j<T.length;j++){
 const z=T[i][3]*T[j][3], d=gcd(z,A),k=z/d+"/"+A/d;
 if(!F.has(k))F.set(k,[]);F.get(k).push([i+1,j+1]);
}
let P=[...F].map(([k,v])=>[k,v.filter(([i,j])=>i!==j)]).filter(([,v])=>v.length);
eq(P.length===240&&F.size===262&&!F.has("672/275"));
eq([1,2,3].map(n=>P.filter(([,v])=>v.length===n).length).join()==="208,28,4");
eq([...F.keys()].filter(k=>k.endsWith("/1")).map(k=>+k.split("/")[0]).sort((a,b)=>a-b).join()==="1,5,7,11,12,16,22");
eq([...F.keys()].filter(k=>k.startsWith("1/")).map(k=>+k.split("/")[1]).sort((a,b)=>a-b).join()==="1,2,3");
```

## A six-label obstruction to gluing valid local orders

Every scalar midpoint sweep orders the pairs for i<j<k as ij < ik < jk. The following list obeys all those triple checks, and is a sequence of adjacent transpositions reversing 123456:

`12 13 14 15 23 24 25 16 26 34 35 36 45 46 56`.

Nevertheless no six real points x₁<⋯<x₆ can realize it by sorted midpoint events. Put g_i=x_{i+1}−x_i. The list contains 14<23, 36<45 and 25<16. Subtract the pair sums: these are g₃<g₁, g₅<g₃ and g₁<g₅. Summing gives 0<0. Thus no real scalar stretch supplies this comparison tape, even though all local swaps and all triples are valid. This is not a smallest-label claim.

```js
const o=[12,13,14,15,23,24,25,16,26,34,35,36,45,46,56],s=[1,2,3,4,5,6];
for(const a of o){const i=s.indexOf(Math.floor(a/10)),j=s.indexOf(a%10);
 if(j!==i+1)throw Error(a);[s[i],s[j]]=[s[j],s[i]];}
if(s.join("")!=="654321")throw Error(s);
for(let i=1;i<=6;i++)for(let j=i+1;j<=6;j++)for(let k=j+1;k<=6;k++)
 if(!(o.indexOf(10*i+j)<o.indexOf(10*i+k)&&o.indexOf(10*i+k)<o.indexOf(10*j+k)))throw Error([i,j,k]);
```
