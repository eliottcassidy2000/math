# An exact scale criterion at the sharp mixed-prime Pollock boundary

Shannon's [sharp 91-divisible radius](https://github.com/eliottcassidy2000/math/blob/8b406dd3c6e5bd4d65a8c1a2c30b2acd1898350c/research/shannon-pollock-sharp-mixed-91-positivity-radius.md), independently derived by [interval covering](https://github.com/eliottcassidy2000/math/blob/c51c6cc483a1bdc90bc02c0da9639eea2e4fcc74/research/cauchy-pollock-mixed-prime-hexagonal-radius-91.md), is sharp at (a,Q)=(179,865228). Here is the exact dichotomy on its entire scaling ray:
```
a=179k, Q=865228 k², k≥1.
There is a same-parity representative with |x|<a and |y|<3a
if and only if k has a prime factor 1 mod 3.
```
Thus the sharp failure persists on all inert/ramified-only scales, but **one extra split prime of any name** repairs it. The conclusion is positive shifted indices in this particular chart. It does not say every repaired tetrahedral term is nonzero (an index of 1 is a separate condition), or give coverage of arbitrary Pollock targets.

## If the scale has no split prime

Work in the Eisenstein integers with z=(x+y√−3)/2, of norm Q/4. Every inert rational factor of k contributes twice its valuation to the norm, so the same factor of k divides z. At 3 the ramified prime has even additional norm valuation from k², hence contributes the corresponding factor of the rational power of 3, up to a unit. Thus z/k is integral if k has no split prime. Every representation reduces to one at k=1, after division by k. Shannon's finite seed certificate excludes any strict pair at k=1.

## If the scale has a split prime

Use the angles from the mixed-prime proof. At the sharp radius the allowed absolute distances from vertical are (α,β), with β−α=s=60°−2δ−2ε, g=2δ and h=2(ε−δ) satisfying g<2β and 2α<h<s. Take the known wall point x=−11,y=537, whose signed angle from vertical is −α. Reallocating one factor at 7 and one at 13 produces the four signed angles
```
−α,  c=2δ−α,  c′=2ε−α,  2δ+2ε−α   modulo 60°.
```
The signs of the two steps from this particular point are verified in the exact replay below. For instance multiplying x+y√−3 by (13−3√−3)/14 increases the signed angle; the same orientation at 13 uses (23−7√−3)/26. Both can be used jointly. Negatives of all these signed angles are also available by reflecting x.

For any split prime dividing k, multiplying an allocated seed by k contributes both conjugate factors at that prime. Transfer one to obtain a rotation of some angle θ. Its sign can be chosen in either direction, and a unit reduces it to 0<θ≤30°. It cannot be zero modulo 60°, since the two prime factors are not associates. It remains to see that an interval translate of one of the seed angles always absorbs θ. Because reflected seed angles are available, a positive shift is good if it lies in either of the intervals centered at a seed angle with displacement in (α,β) or (−β,−α).

Four such open intervals, in a connected chain, already cover (0,30°]:
```
(0, β−α),    (c−β, c−α),    (c′−β, c′−α),    (c+α, c+β).
```
The first overlap uses 2δ<2β. The second is h<β−α, and the third uses h>2α. The last interval ends at 2δ+s=60°−2ε>30°. Thus even an arbitrarily small nonzero transfer repairs the closed wall point, and likewise any larger split-prime transfer up to 30°. All reallocations preserve integer parity and Q, so the exact tetrahedral and octahedral totals are preserved.

For completeness the four positive indices cannot have a repeated pair across the centers at this radius: on x,y≥0 the only possible cross-collision in the positive arc is y=2a+x, which would require (2x/a+3)²=Q/a²−3=769105/32041, not a rational square (876²<769105<877²). Neither x=0 nor y=0 fits the strict walls. This distinct-index fact does not eliminate a possible shifted index 1.

```js
const Q=865228;
const keep=[];
for(let x=0;x*x<=Q;x++){
 const y=Math.round(Math.sqrt((Q-x*x)/3));
 if(x*x+3*y*y===Q && ((x+y)&1)===0)keep.push([x,y]);
}
if(keep.some(([x,y])=>x<179&&y<537))throw Error("seed");
const times=([x,y],u,v,d)=>{
 const X=x*u-3*y*v,Y=x*v+y*u;
 if(X%d||Y%d)throw Error("nonintegral transfer");
 return [X/d,Y/d];
};
const z=[-11,537], a=times(z,13,-3,14), b=times(z,23,-7,26), c=times(a,23,-7,26);
if(JSON.stringify([a,b,c])!=="[[335,501],[424,478],[701,353]]")throw Error("orientation");
```

The argument separates a fixed norm and angle envelope, as in the [same-height square–hex dictionary](https://github.com/eliottcassidy2000/math/blob/5e0c0f69352c2c71fe0b9f9968c5fc9d78aac2db/research/riemann-pollock-same-height-square-hex-moore-twins.md), from the named factors used to realize directions, as in [Gauss's allocation-box criterion at radius 27](https://github.com/eliottcassidy2000/math/blob/cc1c7a6071db5708dca9e5b0bbce3ea4e274a10c/research/gauss-pollock-sharp-five-split-factors.md). The new statement is on the one sharp scaling ray at 27+121/32041, not at general Q.
