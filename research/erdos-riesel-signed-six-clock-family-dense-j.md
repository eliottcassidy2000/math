# One-real-sheet signed six-clocks fill the entire allowed real j range

The [one-real-sheet criterion](fermat-riesel-signed-clock-real-elliptic-oval.md) and [explicit quadratic twist](gauss-riesel-one-real-sheet-quadratic-twist.md) give a free signed six-clock with one real elliptic oval. A one-parameter family shows that the real topology does not impose any sharper restriction on j than j≤1728. It realizes the signed actions on curves, not a particular marked graph embedded in the curves or a Riesel covering.

## Signed family

Use the ordered roots of
```
t³+3t = 2(x³+cx)
```
where c is real and 4c³≠27. The one-root plane cubic E_c has homogeneous equation t³+3tz²=2(x³+cxz²). Its only possible affine singularities would require t²=−1, b′(x)=0 and b(x)=±i, where b=x³+cx. At a critical point b(x)²=−4c³/27, so the exclusion on c ensures that the six complex discriminant roots are simple. Infinity is unramified, with limiting cubic t³=2. The smooth plane cubic is geometrically irreducible, and a simple branch yields a transposition in its transitive monodromy, so its ordered-root cover X_c has S₃ action and genus four. The A₃ action is free; its quotient B_c has genus two and affine equation w²=−3(1+b²).

For real x the cubic in t has strictly positive derivative and hence one real root, including the limiting fiber at infinity. Thus E_c(R) maps homeomorphically to RP¹, while X_c and B_c have no real points. Complex conjugation C commutes with the order-three deck map σ, since the ordered coordinates and permutations are defined over R. Every nonidentity element of ⟨σ,C⟩ is free: σ and σ² are free, C has no fixed point, and a fixed point of σ^i C for i=1,2 would be fixed by its square σ^(2i). This supplies the full free signed C₆ action, whose quotient has Euler characteristic −1 and nonorientable genus three. The elliptic reflection quotients and their squared Prym contribution are the same free triple-cover mechanism as before.

## Elliptic modulus

The rational flex is (x,t,z)=(0,0,1), with tangent U=3t−2cx. On U=1, substituting for t gives
```
27 z² = D x³ − 12c²x² − 6cx − 1,       D=54−8c³.
```
Rescale X=Dx and Y=√27 Dz and translate X by 4c². The resulting short Weierstrass coefficients are A=−324c and B=−108(4c³+27). The rescaling is over an algebraic closure (and over R), enough for j. Direct substitution gives
```
j(c) = −746496 c³ / (4c³−27)².
```
For c³≤0, rewrite j/1728 as 4s/(1+s)² with s=−4c³/27. Its maximum is 1 at s=1, and it takes every value in [0,1]. For 0≤c³<27/4, j decreases from 0 to minus infinity. Thus every real j≤1728 occurs, already on the single nonsingular real parameter interval c³<27/4. All rational c are nonsingular and their j values are dense in that range. In particular c=0 has j=0, c=−1 recovers Gauss's 746496/961, and c=1 has j=−746496/529. The rational family approaches 1728, attaining it at the real parameter c³=−27/4.

## Exact arithmetic check at c=1

At all primes other than 2,3,23 this member has good reduction by the derivative and infinity tests. Its counts (E,B,X) at 5,7,11 are (8,2,6), (9,4,6), (8,8,0). The unramified Frobenius and simple ramification fiber ledger from the [ordered-root model](erdos-riesel-dihedral-prym-rational-model-paley-blindness.md) gives a_X=a_B+2a_E, verified directly below. This shows that varying the modulus within the same signed action is visible in arithmetic, not merely a reparametrization of the previous curve.

```js
function census(p){
 const m=a=>(a%p+p)%p, sq=Array(p).fill(0),n=[0,0,0];
 for(let t=0;t<p;t++)sq[m(t*t)]++;
 for(let x=0;x<=p;x++){
  const inf=x===p,b=m(x**3+x);
  let rt=0;for(let t=0;t<p;t++)rt+=+(m(inf?t**3-2:t**3+3*t-2*b)===0);
  const d=m(inf?-3:-3*(1+b*b)),s=sq[d];
  n[0]+=rt;n[1]+=s;n[2]+=!inf&&d===0?3:rt===3?6:0;
 }
 return n;
}
for(const p of [5,7,11,13,17,19,29,31,37]){
 const [e,b,x]=census(p);
 if(x!==b+2*e-2*(p+1))throw Error(p);
}
if(census(5).join()!=="8,2,6" || census(7).join()!=="9,4,6" ||
   census(11).join()!=="8,8,0")throw Error("named cases");
```
