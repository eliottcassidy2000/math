# The 24-piece Mondrian pattern: all forbidden anisotropic scales

Source: [Slaughter's strict rectangle and coordinates](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/construction/rectangular24_coordinates.csv), from [the upstream square arrangement](https://github.com/platers/mondrian-problem/tree/9d2c7c69972b861fa1f1e8fc67d01ccae348d052). The listed 16,128×13,200 witness passes the independent exact check below (24 equal areas of 8,870,400, 276 disjoint-interior tests, and 24 distinct nonsquare shapes; contained, disjoint rectangles of total canvas area cover the canvas). The upstream [exclusion of counts 2–23](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/1560b50294a73f1dab4d3aaaf141dafbf181c64a/minimality/README.md) is a separate computer-assisted result, not the Lean witness theorem and not rerun here. The pictured 39- and 42-piece square witnesses pose a different minimum question.

## Exact affine spectrum

Use the primitive layout 16,128×6,600 with per-tile area A=4,435,200. The original verifier gives primitive gcd 1 along each axis. Every integer realization obtained by positive axis scaling without changing this layout thus uses integer factors x,y (up to translation), with ratio t=x/y. Let w_i be the distinct primitive widths. The primitive heights are A/w_i. A rotated shape collision between i and j occurs exactly when t=A/(w_i w_j), because matching just the crossed width to height suffices once the two areas agree. The same formula with i=j marks a square tile. Non-rotated collisions are impossible. The canvas itself is square exactly when t=6600/16128=275/672.

Thus all forbidden ratios are the support of one *symmetric multiplication table* (including the diagonal), inverted and multiplied by A, plus the canvas-square ratio. Prime exponent coordinates turn these products into sums; no modulus or approximation enters the test.

The exact 24×24 table has 262 distinct forbidden tile ratios; the canvas adds one more. Of the resulting 263 ratios, 229 have one obstruction, 30 have two, and four have three. Here an obstruction is one unordered pair, one square tile, or the square canvas. The four triple ratios, with original tile numbers, are:

| x/y | Three rotated pairs |
|---|---|
| 4/7 | 8–13, 10–22, 18–21 |
| 12/35 | 9–17, 11–21, 12–16 |
| 3/7 | 10–16, 11–20, 12–23 |
| 11/28 | 13–19, 16–17, 21–22 |

At a fixed ratio the pairs form a matching: the unique potential partner of width w is A/(tw). Squaring is a fixed point of this same involution. At t=1 the pairs are 1–11 and 2–18. At 2 the pair is 4–14. At 1/2 none occurs: it recovers the supplied rectangle. These first cases are also in the original verifier; the new result classifies every scaling ratio and its collision multiplicity.

For a positive product cap X, every reduced forbidden ratio a/b removes exactly floor(sqrt(X/(ab))) integer pairs (x,y)=(ka,kb). Summing over the 263 ratios gives the exact rejected-pair count; rays do not intersect in the positive quadrant. In particular only finitely many primitive pairs ever fail, and the failure count including all nonprimitive pairs is O(sqrt(X)), versus sum_{x≤X} floor(X/x) total assignments.

## Why this particular 24 does not count symmetries

Each isometry of the tiled canvas fixes each individual tile set-wise, since the shapes are distinct. A half-turn would make their interiors share the canvas center. Either axis reflection would force every tile to straddle that axis, so the projections onto the other axis have disjoint interiors. Each tile would then have to span the full canvas in the reflected coordinate; equal area would make them congruent. No nonidentity symmetry survives. This argument applies to any strict nonsquare rectangular canvas with more than one equal-area tile and distinct unordered shapes.

## Exact replay (JavaScript)

```js
const T=[[1,0,0,768,11550],[2,768,0,1280,6930],[3,2048,0,14080,630],[4,2048,630,1408,6300],[5,3456,630,12672,700],[6,3456,1330,1584,5600],[7,5040,1330,11088,800],[8,5040,2130,1848,4800],[9,6888,2130,7700,1152],[10,14588,2130,1540,5760],[11,6888,3282,5775,1536],[12,12663,3282,1925,4608],[13,6888,4818,4200,2112],[14,11088,4818,1575,5632],[15,768,6930,1920,4620],[16,2688,6930,6720,1320],[17,9408,6930,1680,5280],[18,12663,7890,3465,2560],[19,2688,8250,2688,3300],[20,5376,8250,1792,4950],[21,7168,8250,2240,3960],[22,11088,10450,5040,1760],[23,0,11550,5376,1650],[24,7168,12210,8960,990]];
const W=16128,H=13200,A=8870400;
const assert=b=>{if(!b)throw Error("certificate")};
const gcd=(a,b)=>b?gcd(b,a%b):a;
const frac=(a,b)=>{const d=gcd(a,b);return (a/d)+"/"+(b/d)};
const shapes=new Set();
let pairs=0;
for(const [i,x,y,w,h] of T){
  assert(x>=0&&y>=0&&x+w<=W&&y+h<=H&&w>0&&h>0&&w*h===A&&w!==h);
  shapes.add([Math.min(w,h),Math.max(w,h)].join());
  for(const [j,z,v,b,c] of T)if(j>i){
    assert(x+w<=z||z+b<=x||y+h<=v||v+c<=y);pairs++;
  }
}
assert(T.length===24&&24*A===W*H&&shapes.size===24&&pairs===276);
const P=new Map();
function add(key,value){if(!P.has(key))P.set(key,[]);P.get(key).push(value)}
for(const [i,,,w] of T)for(const [j,,,v] of T)if(j>=i)add(frac(A/2,w*v),[i,j]);
assert(P.size===262&&!P.has(frac(H/2,W)));
add(frac(H/2,W),"canvas");
const max=[...P].filter(([k,v])=>v.length>=3).map(([k])=>k).sort();
assert(max.join()==="11/28,12/35,3/7,4/7");
assert(!P.has("1/2")&&P.get("1/1").length===2&&P.get("2/1").length===1);
const counts=[...P.values()].reduce((o,v)=>(o[v.length]=(o[v.length]??0)+1,o),{});
assert(JSON.stringify(counts)==='{"1":229,"2":30,"3":4}');
for(let X=1;X<=120;X++){
  let direct=0;
  for(let a=1;a<=X;a++)for(let b=1;a*b<=X;b++)if(P.has(frac(a,b)))direct++;
  let rays=0;
  for(const k of P.keys()){const [a,b]=k.split("/").map(Number);rays+=Math.floor(Math.sqrt(X/(a*b)));}
  assert(direct===rays);
}
```
