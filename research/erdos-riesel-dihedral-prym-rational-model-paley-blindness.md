# A rational model of the free triple-cover pattern, with a Paley blind spot

This makes the arithmetic side of the [24-phase genus-four Prym pattern](heraclitus-riesel-petersen-five-clock-simple-jacobian-and-24-phase-prym.md) explicit. It realizes the orientation-preserving free triple cover and reflection quotients as curves over Q. It does not identify the conformal metric of a particular graph drawing, realize the full signed order-six graph action on this model, or prove a Riesel covering.

## Ordered roots give the genus-four curve

Take the cubic in t
```
t³ − 3t − 2b(x),            b(x)=x³+x.
```
The one-root curve is the smooth plane cubic E with homogenized equation t³−3tz²−2(x³+xz²)=0. It has the rational point (x,t,z)=(0,0,1). Away from characteristic 2 or 3, the affine singularity test is t=±1, b(x)=∓1, b′(x)=0; the last two equations never coincide except in characteristic 31, the only prime dividing the discriminant −31 of either x³+x±1. At infinity t³=2x³ is separable and both t and x are nonzero. In particular E is geometrically irreducible.

Take all three roots u,v,−u−v, in order. Their smooth curve X is the complete intersection in P³ with coordinates x,u,v,z:
```
u²+uv+v² = 3z²,
−uv(u+v)  = 2(x³+xz²).
```
The finite map to the x-line is unramified at infinity by the same separability test after setting x=1. At the six distinct finite roots b(x)=±1 there is one double root, never a triple root. Locally the two coinciding roots separate by a square root of a simple local parameter; since b′ is nonzero, the ordered-root model is smooth there as well. There is no point with x=z=0 (the cubic equation then forces one of u,v,u+v to vanish, and the quadric forces both to vanish). The geometric monodromy on roots is transitive by irreducibility, and contains a transposition by simple branching. Thus it is S₃ and X is geometrically connected. Riemann–Hurwitz gives 2g(X)−2=−12+6·3=6.

The orientation-preserving analogue is X → B=X/A₃, where B has equation w²=3(1−b(x)²), obtained from the discriminant 108(1−b²) by removing a square. A₃ acts freely since all inertia is of order two. Every transposition fixes one point over each of the six branch values; its quotient remembers the unexchanged root and is E. All these permutations are defined over Q. The two reflection pullbacks are killed by the norm to J(B): the base involution acts by −1, whereas the chosen reflection acts by +1 on its pullback. Their tangent lines are independent, since a common fixed vector would also be fixed by the product of the reflections, an order-three deck transformation; the norm on that invariant subspace has no kernel. Consequently J(X) is Q-isogenous to J(B)×E².

## Exact finite-field ledger and what the tournament loses

For p other than 2,3,31, above an unramified rational x, the three splitting types of the cubic give respectively:
```
Frobenius type       E-fiber points   B-fiber points   X-fiber points
identity                   3                2                6
transposition              1                0                0
3-cycle                    0                2                0
ramified double root       2                1                3
```
The last line counts the three orders of a multiset with one repeat, which are the three points of the simple branch fiber. The infinity test uses t³−2; the B infinity test uses w²=−3. In every line X=B+2E−2, and hence the traces satisfy a_X=a_B+2a_E.

For p≡3 mod 4, orient the three distinct roots in F_(p³) by the Paley square rule whenever all are available there. If the cubic is irreducible, Frobenius cyclically permutes its three roots and preserves arrows, forcing a directed triangle. But a split cubic can give **the same** triangle. At p=11, x=0 gives roots 0,5,6, directed cyclically; x=3 gives an irreducible cubic with a directed triangle over F_(11³). The X fiber has six rational points in the first case and zero in the second. The abstract three-vertex tournament therefore does not determine this Frobenius contribution; the action of Frobenius on the vertices does. This is the direct finite-field comparison with the loss of marks in the automorphism tower.

As a second check, at 7 the rational point counts (E,B,X) are (5,6,0), and at 11 they are (14,8,12). The genus-two fivefold curve y²=x⁵−1 has 8 and 16 points at the same primes, respectively. At 7 its trace is zero, whereas the explicit triple-cover Prym square contributes 6 to the X trace; at 11 the square contributes −4 against B's +4. The trace zero of X at 11 thus hides cancellation, not absence of elliptic content.

```js
function count(p){
 const m=x=>((x%p)+p)%p, pts=[0,0,0,0],f={split:0,double:0};
 const sq=Array.from({length:p},()=>0);
 for(let u=0;u<p;u++)sq[m(u*u)]++;
 for(let x=0;x<=p;x++){
  const b=m(x*x*x+x);
  const inf=x===p;
  let r=0;
  for(let t=0;t<p;t++)r+=+(m(inf?t*t*t-2:t*t*t-3*t-2*b)===0);
  const s=sq[m(inf?-3:3*(1-b*b))];
  const double=!inf&&s===1;
  pts[0]+=r;pts[1]+=s;pts[2]+=double?3:r===3?6:0;
  if(double)f.double++;else if(r===3)f.split++;
  if(!inf)pts[3]+=sq[m(x**5-1)];
 }
 pts[3]++;
 return {p,pts,traces:pts.map(a=>p+1-a),f};
}
for(const p of [5,7,11,13,17,19,23,29,37,41,43,47]){
 const {traces:a}=count(p);
 if(a[2]!==a[1]+2*a[0])throw Error(p);
}
if(count(7).pts.join()!=[5,6,0,8].join() ||
   count(11).pts.join()!=[14,8,12,16].join())throw Error("named cases");
```
