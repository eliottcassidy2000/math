# A quantitative fixed-tag loss for dyadic hexagonal jet packing

For two cutoff-P core marks, P=4k≥8, put h=2k−1 and H=3k². Each added square-zero mark contributes a translate of the projected integer triangle T_h={(x,y)≥0:x+y≤h}. This is the top-weight packing problem for the long-mark model. Fix admissible integer core tags a,b (the triangle projects injectively), let g=gcd(a,b)>0, and set
```
L = [max(0,a,b)−min(0,a,b)]/g,    Q = 16(k+1)L.
```
If r projected triangles fit in a common interval of M integer slots, then
```
2(M−Hr) ≥ M/Q−g.
```
Thus the fixed-tag monomial slope in units of the long cutoff is at least H/(1−1/(2Q)), not just strictly above H. The order **1/L** of this excess is sharp along a family of primitive tag pairs. In particular bounded additive overhead demands linearly growing tag span when the tags are primitive. This makes [Shannon's fixed-tag rigidity](https://github.com/eliottcassidy2000/math/commit/5ce84d61aaac1aab026a5eacaa70a60d9a212ef5) local and quantitative; it concerns monomial tags, not unrestricted polynomial jets.

## Two shadows must be checked at once

Work first with primitive tags and φ(x,y)=ax+by. Write φ(T_h) shifted to have minimum zero, and represent the r copies by their starting positions. Let K be the closed real hexagon |x|,|y|,|x+y|≤k. For a generic δ=(s,t) in the unit square, the lattice points in K−δ are one of two sets:
```
S0: −k≤x,y≤k−1,  −k≤x+y≤k−1      (s+t<1)
S1: −k≤x,y≤k−1,  −k−1≤x+y≤k−2    (s+t>1).
```
The generic qualifier excludes the edges of the square and s+t=1, which do not affect coverage by continuity. The sets are related by S1=−S0−(1,1), and S0 is the signed simplex Δ_(k−1)−Δ_k. Both have H points, and their difference sets lie in T_h−T_h. As in the [hexagonal shadow bound](https://github.com/eliottcassidy2000/math/commit/e2cae7901960b3470e64d95120c5727e33a7c317), their projections are injective and the same starts pack both projected shadows, with each minimum normalized to zero. Their spans are no larger than the triangle span. Therefore in the common interval each shadow has exactly M−Hr holes.

Suppose a subinterval of Q consecutive slots had **no hole in either shadow**. Restore the shifts by letting t0=min φ(T_h), µ_i=min φ(S_i) and lifting the triangle-start set minus t0 to integer centers C in Z². The lifted centers contain every translate by the primitive kernel vector (b,−a). Distinct center differences have hexagonal norm at least 2k: for nonzero projection use disjoint projected triangles, and for zero projection use injectivity on T_h. Hence the translated real hexagons c+K have disjoint interiors.

On the continuous strip of the proposed clean interval, trim a margin (4k+3)L on each side. Every point x in the remaining strip is covered. Indeed write x=n+δ for integer n and generic δ, and choose i by the sum of its fractional coordinates. Since |φ(x)−φ(n)|≤2L and |t0−µ_i|≤(4k−1)L, the integer φ(n)+t0−µ_i lies in the clean interval. No hole in the aligned i-th shadow exactly means n belongs to a lifted integer translate of S_i, so x=n+δ belongs to the corresponding real hexagon. Pass to all fractional coordinates by continuity and local finiteness.

## The primitive period obstructs even a strip tiling

After a fixed linear change of coordinates the real hexagons are regular. In the covered strip, two neighboring tiles must meet face to face wherever their meeting lies strictly inside the strip. A partial overlap of sides would put a vertex on the interior of a side with angles 120 and 180 degrees, leaving a sector of only 60 degrees to cover. A regular hexagon cannot fill that sector locally. Thus crossing a side strictly inside the strip always shifts the center by one of the six full-side shift vectors, all in kZ² (for example k(2,−1), k(−1,2), k(1,1) and negatives).

The central line of the strip meets a tile whose center is within φ-distance 2kL of that line, since |φ|≤2kL on K. Our margins ensure this center c is strictly in the strip. Then c+(b,−a) is also a center in the strip. Join their interiors by a path lying in the open strip, perturbed to avoid its finitely many encountered tiling vertices. Each crossed side gives one of those shifts, forcing (b,−a)∈kZ². This contradicts the primitivity of (a,b) and k≥2. Consequently every block of Q slots has a hole in at least one of the two shadows.

Partition into disjoint Q-blocks. The two hole counts together are at least floor(M/Q)≥M/Q−1, giving the primitive inequality. For general g, restrict to each residue class modulo g and divide its interval by g, which gives the same primitive tag pair, the same L, and r_i copies. Summing the inequality over residue classes gives the displayed bound with −g.

At a monomial cutoff B all top-weight projected translates fit in the final floor(B/D) slots, even with negative offsets or cutoff rounding. Thus for fixed tags and population tending to infinity, the lower slope bound follows. For the matching order from above, use the known lattice construction in the box of side A a multiple of 3k. It supplies A²/H starts at tags (1,A+2k), of normalized span L=A+2k, in width A²+O_k(A). Repeat that bank in disjoint consecutive intervals, leaving the pure core addresses outside the repeated region or reserving their original slots. The same fixed tags then give asymptotic slope at most H+O_k(1/L). This proves the sharp order of the fixed-span tradeoff. It does not prove a sqrt(r) second-order lower bound when tags are free to grow.

## Archive ledger and exact controls

- [March discretization and aliasing](https://github.com/eliottcassidy2000/math/commit/e91d7a5ea8ec637c87de85d5e5cb3d7b0ff1cfa6): a single fractional sampling phase can miss an entire geometric hole. Checking both shadow phases, not one, makes the lift cover a continuous strip.
- [July deck Kirchhoff rigidity](https://github.com/eliottcassidy2000/math/commit/15208844b5c5d1d5aa149959232a154443bb6f1e): local balance can force an arithmetic lattice. Here local side adjacency alone already forces every displacement into kZ².
- [October moving cylinder obstructions](https://github.com/eliottcassidy2000/math/commit/9605e62f324416ddb1a448c5c34ff73f5a9d412): retain the primitive cylinder period rather than comparing only its volume. The period is the incompatible marked vector in this argument.

The exact replay checks both shadow difference containments (91,332 ordered pairs) and the spans for 1,636 injective tag pairs. The strip argument above is the quantitative proof, not inferred from those controls.

```js
let tests=0,pairs=0;
const sub=(x,y)=>[x[0]-y[0],x[1]-y[1]],key=p=>p.join(",");
for(const k of [2,3,4,5,8]){
 const h=2*k-1,H=3*k*k,T=[];
 for(let x=0;x<=h;x++)for(let y=0;x+y<=h;y++)T.push([x,y]);
 const S=[[],[]],D=new Set(T.flatMap(x=>T.map(y=>key(sub(x,y)))));
 for(let x=-k;x<k;x++)for(let y=-k;y<k;y++){
   if(x+y>=-k&&x+y<=k-1)S[0].push([x,y]);
   if(x+y>=-k-1&&x+y<=k-2)S[1].push([x,y]);
 }
 for(const A of S){if(A.length!==H)throw Error("count");for(const u of A)for(const v of A){
  if(!D.has(key(sub(u,v))))throw Error("difference");tests++;}}
 for(let a=-h-5;a<=h+5;a++)for(let b=-h-5;b<=h+5;b++){
  const f=([x,y])=>a*x+b*y, X=T.map(f), L=Math.max(0,a,b)-Math.min(0,a,b);
  if(new Set(X).size!==T.length)continue;
  const base=Math.min(...X),span=Math.max(...X)-base;
  if(span!==h*L)throw Error("triangle span");
  for(const A of S){const Z=A.map(f);if(new Set(Z).size!==H||Math.max(...Z)-Math.min(...Z)!==span)
   throw Error("shadow span");}
  pairs++;
 }
}
console.log({tests,pairs});
```
