# The complete collision atlas of the 24-tile primitive Mondrian pattern

In the [published coordinates](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv), divide the vertical coordinate by two to get the primitive 16,128×6,600 pattern. A positive affine axis scaling by (u,v) preserves equal areas and distinct ordered widths. Tiles i,j become congruent after rotation precisely when u/v=h_j/w_i; equal area implies the other rotated equality automatically. Permit i=j to include square tiles. This is the divisor-pair dictionary: the bad ratio is the common area divided by the product of the two widths. The 300 marked pair tests project onto **262 distinct bad rays**: 228 carry one marked pair, 30 carry two, four carry three, and none carry four.

The four triple rays, writing the primitive scale pair (u,v), are:
     
    (4,7):   (8,13), (10,22), (18,21)
    (12,35): (9,17), (11,21), (12,16)
    (3,7):   (10,16), (11,20), (12,23)
    (11,28): (13,19), (16,17), (21,22)

Each ray's involution is a matching, not just a count: a tile has at most one partner because widths are distinct. At most one square occurs on a ray because all areas are equal. The identity ray carries exactly (1,11) and (2,18). At product two the vertical stretch (1,2) works, but the horizontal stretch (2,1) creates a new collision between 4 and 14. Product three has just one allowed orientation, (1,3); (3,1) fails by (1,12). These are facts for this one affine pattern, not a proof that 24 is the minimum tile count across all patterns.

### Replay
```js
const data="id,x,y,width,height\r\n1,0,0,768,11550\r\n2,768,0,1280,6930\r\n3,2048,0,14080,630\r\n4,2048,630,1408,6300\r\n5,3456,630,12672,700\r\n6,3456,1330,1584,5600\r\n7,5040,1330,11088,800\r\n8,5040,2130,1848,4800\r\n9,6888,2130,7700,1152\r\n10,14588,2130,1540,5760\r\n11,6888,3282,5775,1536\r\n12,12663,3282,1925,4608\r\n13,6888,4818,4200,2112\r\n14,11088,4818,1575,5632\r\n15,768,6930,1920,4620\r\n16,2688,6930,6720,1320\r\n17,9408,6930,1680,5280\r\n18,12663,7890,3465,2560\r\n19,2688,8250,2688,3300\r\n20,5376,8250,1792,4950\r\n21,7168,8250,2240,3960\r\n22,11088,10450,5040,1760\r\n23,0,11550,5376,1650\r\n24,7168,12210,8960,990\r\n";
const g=(a,b)=>b?g(b,a%b):a;
const H=data.trim().split(/\r?\n/).slice(1).map(s=>s.split(",").map(Number));
const R=new Map();
for(let i=0;i<H.length;i++)for(let j=i;j<H.length;j++){
 const h=H[j][4]/2,w=H[i][3],d=g(h,w),k=[h/d,w/d].join();
 if(!R.has(k))R.set(k,[]);R.get(k).push([i+1,j+1]);
}
const count=[1,2,3,4].map(n=>[...R.values()].filter(L=>L.length===n).length);
if(String(count)!=="228,30,4,0"||JSON.stringify(R.get("1,1"))!=="[[1,11],[2,18]]"||
 JSON.stringify(R.get("2,1"))!=="[[4,14]]"||R.has("1,2")||R.has("1,3")||
 JSON.stringify(R.get("3,1"))!=="[[1,12]]")throw Error("atlas");
```
