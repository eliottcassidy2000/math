# One fine grid, several marked seams: no bounded local gluing test

The [single-seam rounding test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/406150235e9371cd6408446ebe6565ff2ec623bb/sources/project-zeros-nearest-rounding-composition-parity-and-drift.md) can be made simultaneous without assuming that the phases can be chosen separately. This is a model for a proposed shared-source chart, not an identification of such a chart in Lean.

Fix the fine width h, choose one fine center phase f modulo h, and let marked coarse grids have widths W_i=m_i h and centers c_i. With nearest rounding and upward ties, let e_i be the fraction of input modulo W_i where coarse-after-fine disagrees with direct coarse rounding. Then

`W_i e_i = dist_h(f, c_i+(W_i-h)/2)`.

The right side is the circular distance, since every coarse cut has the same residue modulo h and moves to its closest fine cut (the seam formula fixes which direction at ties). A bound on displacement of the coarse labels when reread on the fine grid is a second circular constraint centered at c_i. Both kinds of requirements can be kept on the same circle; a labeled cut is not the same constraint as a labeled value.

## Exact answer for a common displacement tolerance

Let a_i = c_i+(W_i-h)/2 mod h and let G be the largest cyclic gap between the distinct a_i. The smallest common tolerance on W_i e_i is (h-G)/2. Removing a largest gap leaves the shortest circular arc containing the marks. Its midpoint attains the bound. Conversely, any phase with tolerance r puts all marks in a closed arc of length 2r, so its complementary open arc has length at least h-2r. The same formula works for a mixture of cut and label constraints at one common tolerance by including both types of centers.

If there are exactly two marks a half-step apart, with widths W_1,W_2, the minimum of max(e_1,e_2) is instead h/[2(W_1+W_2)]. Along a shortest arc, distances sum to h/2 and the optimum divides them in the ratio W_1:W_2. The triangle inequality gives the matching lower bound. For aligned centers this applies to one even and one odd coarse ratio, so choosing a shared phase has a positive cost even when both separate branches can get cost zero.

## Minimal obstructions can be arbitrarily large

For n≥3 choose distinct coarse widths 2h,4h,…,2nh and centers realizing the equally spaced residues a_i = ih/n. Every proper subset has a gap at least 2h/n; the full set has largest gap h/n. At common tolerance h(n-2)/(2n), *every proper subfamily is feasible*, but the full family needs h(n-1)/(2n). This gives both a triangle warning against pair checks and a pentagon warning against triangle checks, with no bounded substitute in the unrestricted phase model. With a linear phase interval on which all relevant circular distances can be unwrapped to ordinary distances, feasibility is intersection of intervals instead and two constraints suffice. This pinpoints a sufficient extra property to look for in the source.

## Exact replay (Node.js)

```js
const q=(x,w,o)=>o+w*Math.floor((x-o+w/2)/w);
const dist=(x,h)=>Math.abs(x-h*Math.round(x/h));
let checks=0;
for(let h of [2,4,6,8])for(let m=2;m<=9;m++)for(let c=0;c<h;c++)for(let f=0;f<h;f++){
 const L=m*h;let d=0;
 for(let j=0;j<L;j++){
   const x=j+0.25;
   if(q(q(x,h,f),L,c)!==q(x,L,c))d++;
 }
 if(d!==dist(c+(L-h)/2-f,h))throw Error("disagreement");
 checks++;
}
function radius(P,h){
 const s=[...new Set(P)].sort((a,b)=>a-b);
 const gaps=s.map((x,i)=>i+1<s.length?s[i+1]-x:s[0]+h-x);
 return (h-Math.max(...gaps))/2;
}
for(let n=3;n<=50;n++){
 const h=2*n, P=Array.from({length:n},(_,j)=>2*j), budget=n-2;
 if(radius(P,h)!==n-1||P.some((_,j)=>radius(P.filter((_,i)=>i!==j),h)!==budget))throw Error("minimal family");
}
console.log({checks,minimalFamilies:48});
```
