# An exact 24-tile affine collision spectrum

**Finite exact result for the marked Mondrian layout.** The 24 published tiles have 262 bad relative axis scales, counting square tiles as bad. The table of pair products has 42 equal-product comparisons. The largest subcatalogue whose pair products (diagonal included) are all different has size 16, and there are exactly 136 such subcatalogues. This is a calculation about one pattern, not a claim about all layouts with 24 tiles.

## Geometric reduction

The [exact coordinates](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv) (Git blob `e9386d851af74b5c11b45cdc098ccc87fd8a9491`) have canvas 16128 × 13200 and common tile area 8870400. Halve every vertical coordinate to get a primitive 16128 × 6600 layout, with widths w_i, heights h_i, and A=w_i h_i=4435200. The coordinate gcd in each direction is one (see replay), so integral affine axis scales of this primitive layout must be integers. Axis scales a,b>0 preserve coverage and equal area, and all widths stay distinct. With r=a/b, tiles i and j are rotated copies iff

    r w_i = h_j  and  r w_j = h_i   iff   r w_i w_j = A.

For i=j the same condition detects a square. Thus the unordered product table with its diagonal is exactly the forbidden-slope dictionary, rather than just a count of tiles. The sum of exponents in each prime valuation is an alternative integer address for a cell of this table. A fixed product pairs each width w with at most one partner A/(r w), so each bad-slope fiber is a matching plus possibly one loop. There are no surviving nontrivial Euclidean symmetries of the displayed rectangular tiling: pairwise noncongruence fixes every tile under a putative symmetry of the canvas, and the tile at the upper left is not fixed by either reflection or the half-turn.

| Number of defects at one ratio | Number of ratios |
|---:|---:|
| 1 | 228 |
| 2 | 30 |
| 3 | 4 |

The 24 diagonal defects occupy distinct ratios. Two share a ratio with a rotated pair: `11/7` gives (17,17) and (14,20), and `11/112` gives (16,16) and (22,24). The four triple ratios are `4/7, 12/35, 3/7, 11/28`. The ratio 1 fails on two pairs; the displayed rectangle uses 1/2, which does not fail. For a square canvas take (a,b)=(275,672), which also avoids the bad ratios and gives the known 4435200-square construction. Thus the 24-piece rectangular certificate is not a separation between rectangular and square existence. The [upstream exclusion through 23](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/tree/main/minimality) is separately computer-assisted and is not proved by this sweep.

## The distinct-product subcatalogue

Two cells at the same ratio impose a forbidden set of labels: their union must not all be retained. There are 30 two-cell fibers and four three-cell fibers, hence 30+4·3=42 distinct forbidden sets (40 four-label sets and two three-label sets). This 42 counts equal-product comparisons, not tiles in a square. Computationally, retaining a multiplicative Sidon subcatalogue is precisely deleting a hitting set from this hypergraph. There are no size-seven hitting sets, and precisely 136 size-eight hitting sets. One deletes labels 1,2,5,16,18,20,21,22. Deleting labels here means suppressing them from the comparison test; it does not delete physical tiles or assert that the rest still tile the rectangle. The framework transfers to any equal-area layout with distinct widths.

## Replay

The rows below are the source coordinates in order [x,y,w,h], using positive y down the page. Run as JavaScript (no dependencies). Coverage follows from disjoint interiors, in-canvas containment and area equality of the finite closed union. The last loop enumerates all seven- and eight-label deletions and therefore gives both the optimality lower bound and counts.

```js
const rows = [[0,0,768,11550],[768,0,1280,6930],[2048,0,14080,630],[2048,630,1408,6300],[3456,630,12672,700],[3456,1330,1584,5600],[5040,1330,11088,800],[5040,2130,1848,4800],[6888,2130,7700,1152],[14588,2130,1540,5760],[6888,3282,5775,1536],[12663,3282,1925,4608],[6888,4818,4200,2112],[11088,4818,1575,5632],[768,6930,1920,4620],[2688,6930,6720,1320],[9408,6930,1680,5280],[12663,7890,3465,2560],[2688,8250,2688,3300],[5376,8250,1792,4950],[7168,8250,2240,3960],[11088,10450,5040,1760],[0,11550,5376,1650],[7168,12210,8960,990]];
const ok = b => { if (!b) throw Error("certificate mismatch"); };
const gcd = (x,y) => y ? gcd(y,x%y) : x;
for (const [i,[x,y,w,h]] of rows.entries()) {
  ok(x>=0 && y>=0 && w>0 && h>0 && x+w<=16128 && y+h<=13200);
  ok(w*h===8870400 && w!==h);
  for (const [u,v,s,t] of rows.slice(i+1)) {
    ok(x+w<=u || u+s<=x || y+h<=v || v+t<=y);
    ok(!((w===s && h===t)||(w===t && h===s)));
  }
}
ok(rows.length*8870400===16128*13200);
ok(rows.every(([,y,,h])=>(y|h)%2===0));
ok(rows.flatMap(([x,,w])=>[x,w]).reduce(gcd)===1);
ok(rows.flatMap(([,y,,h])=>[y/2,h/2]).reduce(gcd)===1);
const w=rows.map(t=>t[2]), A=4435200, products=new Map();
ok(new Set(w).size===24);
for(let i=0;i<24;i++)for(let j=i;j<24;j++){
  const p=w[i]*w[j], a=products.get(p)||[];
  a.push((1<<i)|(1<<j)); products.set(p,a);
}
const bad=(a,b)=>[...products.keys()].some(p=>a*p===b*A);
ok(bad(1,1) && !bad(1,2) && !bad(275,672));
const hist=[0,0,0,0], conflicts=new Set();
for(const f of products.values()){
  hist[f.length]++;
  for(let i=0;i<f.length;i++)for(let j=i+1;j<f.length;j++)
    conflicts.add(f[i]|f[j]);
}
const F=[...conflicts];
ok(hist.join() === "0,228,30,4" && F.length===42);
ok(F.filter(f=>f.toString(2).replace(/0/g,"").length===3).length===2);
function count(k,from=0,mask=0){
  if(k===0)return +F.every(f=>f&mask);
  let s=0;
  for(let i=from;i<=24-k;i++)s+=count(k-1,i+1,mask|(1<<i));
  return s;
}
ok(count(7)===0 && count(8)===136);
const chosen=[1,2,5,16,18,20,21,22].reduce((m,i)=>m|(1<<(i-1)),0);
ok(F.every(f=>f&chosen));
```
