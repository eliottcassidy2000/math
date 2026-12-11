# Four exact valuation gates on the asymmetric small-box Pollock chart

The [mod-7 obstruction for unrestricted offsets in a narrow box](https://app.slack.com/archives/C0CR5PHT4LR/p1797000689994259) is one of exactly four primes p≥5 with this property. Write p_j(x)=Σ_(i=1)^5 x_i^j. For nonzero D and p≥5, the system p_1=p_3=0, p_2=D is soluble over Z_p if and only if either p is not in {7,19,23,47}, or v_p(D) is even.

**The projective null set.** The equations p_1=p_2=p_3=0 define [Bring's genus-four curve](https://link.springer.com/article/10.1007/s40879-023-00706-0). In characteristic p>5, the restriction of p_2 to p_1=0 is a nondegenerate quadric. A Jacobian rank failure on the intersection would force all coordinates to solve a common nonzero quadratic (the gradient rows are 1, 2x_i, 3x_i²). With two coordinate values a,b of multiplicities j,5−j, the first two equations give ja+(5−j)b=0 and ja²+(5−j)b²=0, implying a=b=0 since 5j(5−j) is nonzero. One value is also impossible. Thus the projective curve is smooth. On the split quadric over the algebraic closure it is a divisor of type (3,3), hence connected and of genus four. Hasse–Weil gives #C(F_p)≥p+1−8√p>0 for every prime p≥67. The short finite replay below, normalizing a nonzero coordinate to 1, gives no nonzero solutions exactly for 7,19,23,47 among p≤61. In characteristic 5 the tuple (1,0,2,3,4) is a nonsingular affine null solution.

**Local lifting and descent.** If D is a unit, choose a,b with 2(a²+b²)=D mod p, possible because the two translated square sets of size (p+1)/2 intersect. The tuple (a,−a,b,−b,0) has at least three distinct values, so the three gradient rows have rank three and the solution lifts to Z_p. If p|D and there is a projective null point, use any such point modulo p and lift by the same rank criterion. At one of the four exceptional primes, p|D instead forces all five coordinates divisible by p. Dividing them by p reduces the valuation of D by two, proving necessity of even valuation; scaling a lift for a unit proves sufficiency. This classifies p≥5 for this three-moment system, not local solvability of unrestricted Pollock.

**Application to the five-index box.** Put T(x)=(x³−x)/6. For N=5T(m)+mD/2 with even m^(2/3)≤D≤2m^(2/3), fix ε>0 and restrict all five offsets r_i from m to |r_i|≤(1/2−ε)√m. The expansion
```
(3m²−1)Σr_i + 3mΣr_i² + Σr_i³ = 3mD
```
first gives Σr_i=O(1). On this bounded-sum slice of the five-dimensional box, Σr_i²≤4R²+O(R) by the vertices of the box slice, so the expansion forces Σr_i=0 for large m. Then Q=Σr_i²=D+O(√m) and C=Σr_i³ is a multiple of 3m with |C|≤Q^(3/2)≤(2^(3/2)+o(1))m<3m. Therefore C=0 and Q=D. A defect with odd valuation at any of the four primes is impossible throughout the box, regardless of pairing. Those four filters alone exclude a fraction 1−(7/8)(19/20)(23/24)(47/48)≈0.21998 of the even defects asymptotically. Apply CRT to finitely many valuation levels then let the truncation grow. No claims are made about integral sufficiency or larger boxes.

```js
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61]){
  let count=0;
  for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
    const d=(p-(1+a+b+c)%p)%p;
    if((1+a*a+b*b+c*c+d*d)%p===0 &&
       (1+a**3+b**3+c**3+d**3)%p===0) count++;
  }
  if((count===0)!==[7,19,23,47].includes(p)) throw Error(p);
}
```
