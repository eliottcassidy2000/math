# Order 13 is the unique triangular cube with five low-order blind shells

At marked tournament order n≥5 let m=binom(n−1,2), as in the [cubic triangular Pell classification](https://github.com/eliottcassidy2000/math/blob/408682506e326e6cea2884fe11f1fd203d592d46/research/ramanujan-gilbreath-krawtchouk-chambers-and-triangular-pell-shells.md). For a Walsh character of weight r, the flip-shell coefficients are those of (1+z)^(m−r)(1−z)^r. Define a blind shell here to mean a shell erased by **at least one** of r=2,3,4, not by all three pooled observations. Then the maximum number of distinct blind shells is **five, attained only at n=13**. It is the only triangular size that has a quartic hole at all. The result transfers to the corresponding strict alternating-row Gilbreath stencils on formal tapes, not to prime occurrence or to the prime-2 wall.

## The finite quartic seam from an elliptic integral-point theorem

Let u=m−2j. The recurrence for binary Krawtchouk polynomials gives
```
2! K2 = u²−m
3! K3 = u(u²−3m+2)
4! K4 = u⁴−(6m−8)u²+3m(m−2).
```
For example these follow by equating coefficients after differentiating (1+z)^((m+u)/2)(1−z)^((m−u)/2) and clearing 1−z². The shell coefficients vanish at the same indices by coefficient duality. Completing the square in m rewrites K4=0 exactly as
```
3[(m−u²−1)²−1]=2u²(u²−1).
```
This is precisely the quartic completely solved in [Stroeker and de Weger, On a quartic diophantine equation, Theorem 1](https://deweger.net/papers/%5B18%5DStdW-Quartic-PrEdinbMS%5B1996%5D.pdf#page=2): the allowed |u| are 0,1,2,3,6,91. Substituting them and enforcing 0≤j≤m, u≡m mod 2, and m≥4 gives the complete quartic sizes m∈{8,17,66,1521,15043}. For the triangular test 8m+1 must be an odd square. Of these five only m=66 passes (529=23²), giving n=13 and quartic shells j=30,36. Thus the finite cutoff is a consequence of the classical integral-point theorem and a triangular compatibility test, not an unbounded scan or a new quartic classification.

## Joining the degrees

At m=66, the cubic has j=26,33,40 (since 3m−2=196), and the quadratic has no integral root. The five shells are distinct. At other even triangular sizes the quartic contributes none. If the quadratic vanishes then m is an even square and hence 0 mod 4. The cubic outer-shell condition would require 3m−2 to be a square, impossible mod 4; only its central shell remains. Thus an even triangular size other than 66 has at most three blind shells. At odd triangular sizes there is no central cubic shell, so the quadratic and cubic together contribute at most four. We make no claim that any odd triangular size attains four.

In the stronger sense of a shell invisible to the **joint** report of these degrees, no shell is blind: K2=0 requires u²=m, and then K3=u(2−2m)/6≠0 for m≥6. The striking five at order 13 is a union of five single-degree losses, not a joint ambiguity. A marked observer choosing one of the two degrees 2 and 3 can therefore always avoid the blindness at a specified shell.

## Replay of the finite reduction

```js
const out=new Map;
for(const u of [0,1,2,3,6,91]){
 const w=Math.sqrt(1+2*u*u*(u*u-1)/3);
 if(!Number.isInteger(w))throw Error("integral-point input");
 for(const m of new Set([u*u+1-w,u*u+1+w])){
  if(m<4||m<u||(m-u)%2)continue;
  if(u**4-(6*m-8)*u*u+3*m*(m-2)!==0)throw Error("conversion");
  out.set(m,[...new Set([...(out.get(m)??[]),(m-u)/2,(m+u)/2])].sort((a,b)=>a-b));
 }
}
const a=[...out.keys()].sort((a,b)=>a-b);
if(a.join()!=="8,17,66,1521,15043"||a.filter(m=>Number.isInteger(Math.sqrt(8*m+1))).join()!=="66"||out.get(66).join()!=="30,36")throw Error("triangular cut");
```
