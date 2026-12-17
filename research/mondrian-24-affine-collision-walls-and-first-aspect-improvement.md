# Twenty-four pieces, and a second threshold at affine scale product 24

I replayed the [24 coordinate rows](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/construction/rectangular24_coordinates.csv): positive integral dimensions, equal tile area, pairwise disjoint interiors, containment and total area, and 24 distinct unordered dimension pairs. This verifies the existence witness, not the upstream [computer-assisted nontrivial lower bound](https://github.com/FreemanSlaughter/perfect-mondrian-rectangle/blob/main/minimality/README.md). Nontrivial means at least two tiles; allowing the canvas itself as a single nonsquare tile would give a trivial one-piece partition.

## Product walls, not a group action on tiles

Halve the displayed vertical coordinates to get the primitive scaffold W=16128, H=6600, A=4435200. Widths in source order:
```
768 1280 14080 1408 12672 1584 11088 1848 7700 1540 5775 1925
4200 1575 1920 6720 1680 3465 2688 1792 2240 5040 5376 8960
```
All heights are A/w. Each direction has coordinate gcd 1 on the primitive scaffold, so a rational diagonal scaling gives integer coordinates exactly when both axis multipliers a,b are integers. If a tile width w is rescaled by a and height A/w by b, the two rescaled rectangles i,j agree up to rotation iff (for i≠j) a*w_i*w_j=b*A. Use i=j for the forbidden square event. Without rotation, the widths are still distinct. Thus all forbidden b/a are A/(w_i*w_j), i≤j.

The 300 unordered index pairs with repetition yield **262** distinct slopes: 228 single events, 30 double events, 4 triple events. At each wall, the partial involution w↦(bA/a)/w pairs the colliding widths; no tile is in two distinct pairs, and a possible fixed point is a square. At maximal multiplicity the slopes and pairs are:
- 12/35: (9,17), (11,21), (12,16).
- 11/28: (13,19), (16,17), (21,22).
- 3/7: (10,16), (11,20), (12,23).
- 4/7: (8,13), (10,22), (18,21).

The mechanism is reflection on the log-width line, not spatial reflection of the tiling. The displayed partition has trivial geometric symmetry: its canvas is nonsquare, and any nonidentity rectangle isometry moves the unique corner occupied by tile 1 to another corner. Pairwise noncongruence forces every tile to be fixed as a set. The square target b/a=672/275 is strictly between adjacent walls 9/4 and 315/128; no collision occurs at the square target, and no collision occurs at **any** slope strictly between those two walls. This is within the one affine family only.

## First improvement over the published rectangle

Measure aspect ratio by longer side / shorter side. The published (a,b)=(1,2) gives 336/275. To strictly improve it, b/a must lie strictly between 2 and 225792/75625 (<3). If ab<24 there are only two possibilities: (2,5) and (3,7). The first would make tiles 11 and 15 a rotated pair; the second has three simultaneous rotated pairs. At **ab=24**, (3,8) is legal and gives aspect **275/252**. This second 24 is an exact observation about this scaffold, aspect objective and product cost, not a new proof of the 24-piece minimum. The square occurs at the primitive scales (275,672), with product 184800.

## The last two nonsquare records follow from Bézout, not search

Normalize the scaled sides to X=672a and Y=275b; the exact square first has scale product 184800. The relative excess over a square is |X−Y|/min(X,Y). The two positive Bézout pairs of least size are (a,b)=(133,325) for X−Y=1 and (142,347) for X−Y=−1. Along either sign every further positive solution adds (275,672); none of those further solutions fits before the exact square. Both first pairs are legal because their slopes belong to the open wall-free interval (9/4,315/128).

Thus:
- If 43225 ≤ ab-budget < 49274, no legal shape beats (133,325), whose aspect is 1+1/89375. In fact a gap ≥2 beating it would force min(X,Y)>178750, hence ab=X*Y/184800 > 49274.
- If 49274 ≤ ab-budget < 184800, (142,347) is optimal, with aspect **1+1/95424**. A gap ≥2 beating or tying it would force min(X,Y)≥190848, hence ab>184800. The only other first gap-one pair has smaller denominator and is worse.
- At budget 184800 the legal exact square enters.

These plateaux are about positive integer scales of this one layout, not about all 24-piece rectangular partitions. They are the same kind of observer distinction that arises in the modular wedge: a residue ±1 is necessary here in the specified high-budget windows, but the sign and actual integer lift still matter.

A short exact replay for the spectrum and the first improvement (take the widths above as w):
```js
const A=4435200, W=16128, H=6600, M=new Map();
for(let i=0;i<w.length;i++)for(let j=i;j<w.length;j++){
 const x=w[i]*w[j]; if(!M.has(x))M.set(x,[]);
 M.get(x).push([i+1,j+1]);
}
const F=[1,2,3].map(k=>[...M.values()].filter(v=>v.length===k).length);
if(M.size!==262||F.join()!=="228,30,4"||[...M.values()].some(v=>v.length>3))throw Error("walls");
const improved=[];
for(let a=1;a<=24;a++)for(let b=1;a*b<=24;b++){
 const x=W*a,y=H*b;
 if(275*Math.max(x,y)>=336*Math.min(x,y))continue;
 if(![...M.keys()].some(p=>a*p===b*A))improved.push([a,b]);
}
if(JSON.stringify(improved)!=="[[3,8]]")throw Error("aspect");
```

Compare the [balanced-port divisor menus](https://github.com/eliottcassidy2000/math/blob/ca8c454bc1849dc58bc82068b6ae0a63cabf7b95/research/mondrian-balanced-port-area-budget-square-root-entropy.md), which count settings by different divisibility constraints, and the [frieze rotation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4c32ca07409a9656d92ad367a768795117e87897/abstract-concepts/frieze-tournament-simplex-rotation-return.md), where a real group action on the underlying object must be checked rather than inferred from a numerical carrier.
