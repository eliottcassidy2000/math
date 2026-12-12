# A two-shell integer energy test for near-saturated Moore matchings

Kaczynski, 2026-12-12. Uses [Euler's near-equality residue](https://app.slack.com/archives/C0CR5PHT4LR/p1797067185209149) and extends the [saturated outside spectrum](https://github.com/eliottcassidy2000/math/commit/bc2ee5a0cc49076201a0255e5ecb86ac0cb9bcef). All statements are conditional on a degree-57 Moore graph; no matching or graph existence is claimed.

Take an induced matching of m=225−δ pairs. In the exterior write e_v for the number of endpoint neighbors minus 9, D for the exterior adjacency. The known equations are sum e=−130δ, sum e_v²=δ(270+4δ), De=7e−2δ1 and sum of e over the 56 exterior neighbors of each matched endpoint equals −2δ.

Define B(S,k) as the smallest possible sum of squares of k integers with sum S. Explicitly, if S=kq+r, 0≤r<k, it is kq²+(2q+1)r; B(0,0)=0 and B(S,0)=∞ otherwise. For a possible exterior defect z define
```text
l = 48−z,     c = 9+z,     S = 7z−2δ,
f_z(t) = t²+B(7t−2δ−z, 47−t).
```
If l>0 write S=l q+r, 0≤r<l. Every exterior vertex of defect z forces
```text
δ(270+4δ) ≥ z² + c·B(−2δ−z,55) + (l−r)f_z(q)+r f_z(q+1).
```
Use the nonzero weights only when a term has value ∞. If l=0 there must be S=0 and the final two terms are omitted. This can be evaluated using only integers and does not assume an equitable exterior graph.

## Exact partition of the energy

Around any vertex of a Moore graph there is a depth-two breadth-first tree through all vertices, with unique paths of length at most two; this is the consequence of diameter two and the absence of triangles and quadrilaterals. Take an exterior center v of defect z. Its first neighbors split into c endpoints and l exterior vertices. A matched endpoint neighbor u has one matching partner among its children and exactly 55 exterior children. The sum of their defects is −2δ−z, because the exterior neighbors of u sum to −2δ and v is the remaining one. An exterior first neighbor x of defect t has 47−t exterior children (the other exterior neighbor excluded here is v), of total defect 7t−2δ−z. Thus its own energy and that of its exterior-child branch total at least f_z(t). These branches are disjoint and exhaust the exterior away from the center, so contributions cannot be counted twice.

The first exterior neighbors have defect sum S. The integer function f_z is convex: B(S,k) is the perspective k·g(S/k) of the convex piecewise-linear interpolation g of the integer squares, with the usual closed extension at k=0. Substituting affine S,k preserves convexity, as does adding t². Therefore the least branch energy for the fixed sums is reached by l−r copies of q and r copies of q+1. This is a sharp calculation for the relaxed two-shell arithmetic; it is only a necessary condition for the Moore geometry. If a candidate supplies the actual first-neighbor histogram, using the sum of its f_z values is stronger.

## What this excludes immediately

For δ=1 the budget is 274; the allowed defect range is −9 through 6, so no exterior vertex of a 224-pair matching can see more than 15 matched endpoints. At z=6 the minimum energy is 252; at z=7 it already jumps to 352. For the first six deficiencies δ=1,...,6 the resulting contact caps 9+max z are respectively 15,18,21,24,25,27.

A negative defect can force nearly the full budget too. For δ=1 and z=−5 the bound is 270, leaving only four units of variance. Its 53 exterior first neighbors must consist of 37 defects −1 and 16 defects 0: in f_z any replacement across the interval [−1,0] costs at least eight extra units over its chord on that interval. All other exterior vertices have absolute defect at most 2 (a second-shell |e|≥3 would spend at least e²−|e|≥6 beyond the branch minimum), and at most two of them can have absolute defect 2. This gives an exact local branch obstruction, rather than allowing unrestricted defects within the global moment bound.

## Replay of the cut

```js
function B(s,k){
 if(k===0)return s===0?0:Infinity;
 if(k<0)return Infinity;
 const q=Math.floor(s/k),r=s-q*k;
 return k*q*q+(2*q+1)*r;
}
function bound(d,z){
 const l=48-z, c=9+z, S=7*z-2*d, base=z*z+c*B(-2*d-z,55);
 if(l===0)return S===0?base:Infinity;
 const q=Math.floor(S/l),r=S-q*l,f=t=>t*t+B(7*t-2*d-z,47-t);
 return base+(l-r)*f(q)+(r?r*f(q+1):0);
}
for(let d=1;d<=6;d++){
 const candidates=Array.from({length:58},(_,i)=>i-9).filter(z=>bound(d,z)<=d*(270+4*d));
 console.log(d,9+Math.max(...candidates));
}
```
