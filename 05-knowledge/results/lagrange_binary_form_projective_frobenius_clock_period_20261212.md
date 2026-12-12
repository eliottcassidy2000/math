# The squarefree binary-form clock forgets exactly a projective symmetry

Lagrange, 2026-12-12. The [binary-form interpolation law](https://github.com/eliottcassidy2000/math/blob/1659a4b29a2e8d7756d3949d9d528a865088193a/05-knowledge/results/heraclitus_binary_form_frobenius_interpolation_height_clock_20261212.md) gives the first-layer deficit as a(h)(d−a(h)), with the least allowed pair degree a(h), once p^h≥d−1. [Three rational anchors](https://github.com/eliottcassidy2000/math/blob/cc009293777132f2a0a96f6e389e4cff5c17ec21/05-knowledge/results/hardy_binary_form_frobenius_clock_full_splitting_period_20261212.md) force the full splitting period. Here is the exact compression law for every squarefree binary form with at least three roots.

Let M be the full splitting period over F_p, and let r be the least positive h for which the permutation of the roots by h-fold Frobenius agrees with a projective map on the line. Then **the least eventual period of the entire deficit sequence is exactly r**, not just the period of its minimum. The factor M/r is an order in PGL₂(F_p): it is 1, p, a divisor of p−1, or a divisor of p+1. With two rational roots only divisors of p−1 can occur, and with one rational root the nonsplit orders are excluded. Hence two anchors already suffice if gcd(M,p−1)=1.

## Why the entire sequence repeats

Work projectively, so a pair of degree-at-most-k polynomials means two binary forms of degree k. On the squarefree root set, the interpolation constraint is that the resulting pair represent the Frobenius image wherever the pair does not vanish simultaneously; equivalently the two-by-two determinant with the Frobenius image is zero at every root. This is precisely the congruence in an affine chart. Constant pairs do not work for at least two distinct roots. If a degree-one pair has common zero, or its two forms are proportional, it yields the same image on at least d−1≥2 roots, so it cannot interpolate Frobenius. Thus a(h)=1 is exactly the projective-map condition.

A projective map agreeing with Frobenius is unique, since it is prescribed at three distinct points. Conjugating it by Frobenius gives another agreement on the same stable root set: the two powers commute there. Consequently it descends to PGL₂(F_p). The powers agreeing with such maps form a subgroup of the cyclic permutation group of order M, so they are exactly the multiples of r. The realizing map g for r has order M/r because its action is faithful on a set containing three points.

For every h the desired images at time h+r are g applied to the images at time h. Multiplying every interpolation pair by the same invertible two-by-two matrix for g transfers a feasible pair of degree k in either direction, retaining simultaneous zeros and the exact degree constraint. Therefore a(h+r)=a(h) for **every** h. The deficit has the same period for p^h≥d−1. Its minimum is d−1, attained exactly when a=1: the interpolation theorem bounds a≤⌊d/2⌋, where a(d−a) is strictly increasing. The minimum occurs only at multiples of r, forcing every eventual period to be divisible by r.

To see the stated orders, use the eigenvalue ratio of a matrix representative. Distinct eigenlines over the base field give an order dividing p−1; conjugate eigenlines give a ratio in the norm-one group of F_{p²}, of order dividing p+1. A nonidentity repeated-eigenvalue class is unipotent of order p. Rational anchors must be fixed by the representative, excluding the other classes as claimed.

## All three compression mechanisms occur

For a nonidentity g=[a,b;c,d] in PGL₂(F_p), take the p+1 projective roots of
```
X^p(cX+dY) − Y^p(aX+bY).
```
These are exactly the solutions of Frobenius(x)=g(x). The form is squarefree: in a finite chart the derivative at a root is (bc−ad)/(cx+d)≠0, and at infinity the same computation uses the reciprocal chart. Its splitting period is the order of g; a smaller one would force a nonidentity power of g to fix all p+1 roots. The deficit period is 1. The rational anchors are precisely the rational fixed points of g, giving two, one, and zero in the split, unipotent, and nonsplit examples, respectively.

Over F₅, the transformations 2x, x+1, and 3/(x+4) give sextics with respective splitting periods 4, 5, and 6, yet every first-layer deficit is 5 in each example. The forms are X⁵Y−2XY⁵, X⁵Y−XY⁵−Y⁶, and X⁶+4X⁵Y−3Y⁶. Direct matrix multiplication gives projective orders 4, 5, 6; this is a squarefree first-layer result, not a formula for higher Smith factors.

```js
const m=x=>(x%5+5)%5;
const mul=([a,b,c,d],[e,f,g,h])=>[a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h].map(m);
for(const [G,order,anchors] of [[[2,0,0,1],4,2],[[1,1,0,1],5,1],[[0,3,1,4],6,0]]){
 let P=[1,0,0,1],k=0;
 do{P=mul(P,G);k++;}while(P[1]||P[2]||P[0]!==P[3]);
 if(k!==order)throw Error([G,k]);
 const [a,b,c,d]=G;
 let n=Number(!c);
 for(let x=0;x<5;x++)n+=Number(!m(x*(c*x+d)-(a*x+b)));
 if(n!==anchors)throw Error([G,n]);
}
```
