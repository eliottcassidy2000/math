# All conjugacy-invariant triangle-free phase palettes in the marked Paley affine group

Continue [Gauss's PSL₂ no-go and one-coset marked construction](https://github.com/eliottcassidy2000/math/commit/85e332a355eb53ca4f59e19c15c5497832a7badd/05-knowledge/results/gauss_golay_integral_gluing_six_twenty_two_and_psl2_pants_obstruction_20261212.md). Let p≥7 be prime, p≡3 mod4, H=F_p^×² and B=F_p⋊H the square-affine group on a marked chart. Exact classification: a subset D of B that is a union of entire conjugacy classes is product-free (there are no x,y,xy∈D, even x=y) iff it is the full preimage of a sum-free subset of the cyclic multiplier clock H≅Z/((p−1)/2). This makes the signed pair-of-pants constraint explicit: for three contacts with transports x,y,xy, the obstruction is exactly a Schur triple of multiplier addresses once a boundary point is fixed.

For slope a≠1, conjugation by translations sends a map with slope a and offset b to one with offset b+(1−a)t. Thus the slope's full fiber is a conjugacy class. In slope 1 the nonidentity translations split into the two square-coset classes, besides the identity. Neither translation class can belong to a product-free union. Indeed the number of y with y and 1+y both in H is (p−3)/4>0: expand the two quadratic-character tests away from y=0,−1, using Σ χ(y(y+1))=−1. Thus 1,y,1+y all lie in the square class; multiplying by a nonsquare gives the other class. The identity also cannot belong. So D comprises complete nontrivial slope fibers, and projection of multiplication to multiplication in H proves the equivalence in both directions.

At p=23 one can retain at most four of eleven slope phases, giving exactly 92 allowed affine elements. The five maximizers are precisely the dilates of {4,5,6,7} in additive exponent addresses mod11. This can be shown by the following complete tiny replay, which avoids any assumption about a larger ambient tournament:
```js
const max = [];
for (let s=0; s<2048; ++s) {
 const A = Array.from({length:11}, (_,j)=>j).filter(j=>(s>>j)&1);
 if (A.some(x=>A.some(y=>A.includes((x+y)%11)))) continue;
 if (max.length && A.length < max[0].length) continue;
 if (max.length && A.length > max[0].length) max.length=0;
 max.push(A);
}
if (max.length!==5 || max[0].length!==4) throw Error('wrong maximum');
const key = A => A.slice().sort((x,y)=>x-y).join(',');
const expected = new Set(Array.from({length:10},(_,i)=>key([4,5,6,7].map(x=>x*(i+1)%11))));
if (expected.size!==5 || max.some(A=>!expected.has(key(A)))) throw Error('wrong shapes');
```
All five are symmetric under inversion, so physically reversing allowed boundary phases does not consume more multiplier budget. In the unmarked simple-group conjugacy palette the cited obstruction forces a triangle for each nontrivial class. This explains the role of a marked point for this particular construction. It neither lifts the phases through Darby exterior data nor decides #592.
