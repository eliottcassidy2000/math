# Universal-aspect Mondrian rectangles with 42 through 100 tiles

The [one-strip transpose ladder](https://github.com/eliottcassidy2000/math/blob/e042c1827806382d2351197bd6b575f1754418f/research/mondrian-integer-perfect-square-for-every-tile-count-at-least-42.md) gives square layouts at all counts from 42. The [42-piece aspect calculation](https://github.com/eliottcassidy2000/math/blob/dcb90cee8da7c36e17fccc8f46bbf76435a4ccd1/research/mondrian-42-profile-all-integral-rectangle-areas-without-factoring.md) keeps one orientation and one integer grid. A different question is whether a fixed tile count can fill **any rational rectangle** after a common grid refinement. For each count **42 through 100**, the answer is yes: affine-scale either the named square profile or its transpose. A finite exact reciprocal test below certifies all 59 counts, without sampling aspect ratios.

## One reciprocal-set test covers every aspect

Let h_i be the distinct normalized heights of n equal-area tiles in a unit-square layout; normalized widths are 1/(n h_i). Stretch to a rectangle of width W and height H. Tiles keep equal area and distinct oriented heights. A collision between different tiles can only be a swapped-side collision, and happens exactly when
```
W/H = n h_i h_j   for i<j.
```
Write B for this finite set of positive rationals. Transposing first replaces the bad aspect set by its elementwise reciprocal B^{-1}. Thus these two profiles together cover **every** positive aspect if and only if B and B^{-1} are disjoint. This condition tests absolute dimensions after affine scaling; it is not just a check that the square is perfect.

For the published 42-tile seed, B has 577 distinct values and its intersection with its reciprocal is empty. The same test through the one-strip recurrence passes every n from 43 through 100. The first six bad-set sizes (42 through 47) are 577, 617, 660, 704, 747, 793. The proof needs no claim that absence of reciprocal collisions persists after the certified range.

For a specified rational box, calculate its aspect exactly, select a good orientation, and scale coordinates rationally. A common integer refinement then puts the entire box and filler on one integer lattice. The claim is not that the original unreﬁned integer box necessarily has enough coordinate resolution. In particular a rational rectangular hole of such a tile-area count can always be filled internally; selecting orientations in several holes to avoid *cross-box* or already placed collisions is a separate test. As in the [independent binary-menu obstruction](https://github.com/eliottcassidy2000/math/blob/cd5cdc658bcba60b6451dd23d4ef8188309642bd/research/mondrian-two-terminal-lcm-composition-barrier.md), fixed boxes and these two alternatives give an exact 2-SAT check for those cross-conflicts, not a guarantee of success. A nonrectangular connected hole needs a decomposition or other construction first.

## Exact replay

Heights in the seed below are the physical heights of its 42-piece primitive rectangle divided by its primitive height, as in the [pinned dimensions extraction](https://github.com/eliottcassidy2000/math/blob/4f2bd209876cd0ea7de45e6af26901a48576d09a/research/mondrian-integer-port-divisor-law-and-primitive-rectangle.md). The one-strip recurrence is h↦1/(n h) for inherited tiles at the new count n, and height 1/n for the new strip.

~~~js
const seed=[1182720,619520,591360,571725,557568,532224,519750,506880,487872,485100,483840,465696,443520,441000,423360,406560,388080,369600,363825,352800,330750,304920,277200,266805,242550,207900,189000,121275,110250,101640,92400,81312,77616,73920,70560,69696,66528,63360,61952,60480,59136,56320];
const gcd=(a,b)=>b?gcd(b,a%b):a;
function red(a,b){const g=gcd(a,b);return[a/g,b/g];}
let h=seed.map(a=>red(BigInt(a),2257920n));
const counts=[];
for(let n=42;n<=100;n++){
 if(n>42){h=h.map(([a,b])=>red(b,BigInt(n)*a));h.push([1n,BigInt(n)]);}
 if(new Set(h.map(x=>x.join())).size!==n)throw Error("equal oriented heights");
 const B=new Set();
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const [a,b]=red(BigInt(n)*h[i][0]*h[j][0],h[i][1]*h[j][1]);
  B.add(a+"/"+b);
 }
 for(const x of B){const [a,b]=x.split("/");if(B.has(b+"/"+a))throw Error("reciprocal collision at "+n);}
 counts.push(B.size);
}
if(counts.slice(0,6).join()!=="577,617,660,704,747,793")throw Error("seed count");
~~~

This extends the square construction only to rational rectangular boxes at the stated finite tile counts. It does not fill the current stepped gate, solve general packing, or yield a SAT reduction.
