# The Berggren orientation pullback is an explicit genus-one torsor

The [Frobenius census over λ](https://github.com/eliottcassidy2000/math/blob/395c1ea9dd78612791420ae73949714d3e58871b/research/berggren-characteristic-three-exact-frobenius-fibers.md) treats λ as the input. The actual Berggren tree samples the **parent t**, not λ uniformly. Pulling back the orientation sheet to t gives an explicit genus-one curve and an all-good-prime trace formula for the oriented four-distinct charts.

Let (P(t)=(t−1)^3(t+1)), (L(t)=−P(t)/(4t)), and (Q(t)=3t^4−16t^3+30t²−32t+27). The [four-port discriminant](https://github.com/eliottcassidy2000/math/blob/f4ea8c70ff2e62d637aa3d130c6ef7267026e09e/research/berggren-cross-ratio-tetrahedral-specialization-at-five.md) has the orientation square class (-(27λ²+46λ+27)). Direct substitution yields
```
16t² (27L(t)²+46L(t)+27) = (3t²+2t+1)² Q(t).
```
Thus the normalized orientation pullback is (Y²=−Q(t)), with homogeneous interpretation at infinity. This normalization removes the square part of the pulled-back discriminant; it does not turn a singular fiber of the original quartet into four distinct sheets.

The binary quartic −Q has invariants I=336 and J=10368. The classical [binary-quartic Jacobian formula, stated in Fisher's primary paper](https://www.dpmms.cam.ac.uk/~taf1000/papers/bq-ctp.pdf#page=2) gives (Y²=X³−9072X−279936). Scaling X=36x and Y=216y gives the simple Jacobian
```
E : y² = (x+1)(x+2)(x−3).
```
Its discriminant is (2^8·5²), so it has good reduction at each odd prime except five. The quartic itself has discriminant (2^{16}·5²). In characteristic three the quartic is directly (Y²=t³−t), agreeing with the corresponding reduction of E. At five it becomes (2(t²+4t+2)^2). Over the reals Q is strictly positive by the displayed identity (or its continuous values at 0 and infinity), since the quadratic in L has negative discriminant and positive leading coefficient. Thus the orientation torsor has no real point even though its Jacobian has rational two-torsion and the torsor has many finite-field points. This is a literal local-versus-archimedean distinction in the marked orientation problem, not a Hasse-principle claim.

## Exact signed portrait on good Berggren charts

Let p≥7, χ the quadratic character with χ(0)=0, and (a_p=p+1-\#E(F_p)). Keep just the G parent charts whose four values are distinct modulo p, as in the [exact collision census](https://github.com/eliottcassidy2000/math/blob/9891eb24e468b0fe3409811ab2de65eb3a561474/research/berggren-four-port-prime-power-collision-depths.md). Count positive, negative and zero values of the **normalized** orientation character χ(−Q) on those charts. Put
```
G = p−5−χ(−1)−χ(2),
Z = (1+χ(−2))(1+χ(−5)),
U = 4χ(−3) + (1+χ(−1))χ(2) + (1+χ(2))χ(−2),
D = −a_p − U.
```
The three counts are ((G−Z+D)/2) positive, ((G−Z−D)/2) negative, and Z zero. Zero refers to the extra branch contact, not to the original pair coincidences. At primes where t hits a double critical sheet, normalization can make sense even though the quartic over its cross-ratio value is singular. In particular do not interpret a normalized sign at such a point as a Frobenius cycle type on four unbranched sheets.

To prove the sign sum, a smooth genus-one curve over a finite field has a point and the same point count as its Jacobian. Thus the total character sum on the parent projective line is −a_p. At the excluded 0, infinity, ±1 the removed contribution is χ(−3) each. At roots of t²=−1, one has −Q(t)=16t and χ(t)=χ(2) (the split case is p≡1 mod 4). At roots of (t−1)²=2, one has −Q(t)=8(2t−5), whose class is −2 because (2t−5=−(1∓\sqrt2)^2). This proves the subtraction U.

For Z, the extra branch values of L lie in Q(√−2). At (λ=(-23+10s)/27, s²=−2), the quartic f_λ has double root (u=(-1−s)/3). Dividing out (t−u)² gives a quadratic with discriminant (4((u−1)²+u^{−2})=-20(1+s)²/9). The other branch behaves conjugately. This gives the four simple preimages of the two extra branch values, exactly the four roots of Q. Their splitting field is the biquadratic Q(√−2,√−5), acting regularly on the four roots, so over a good prime there are either four or none, as in Z. None is among the excluded charts by the evaluations above.

## Exact interpretation and replay

The [CRT mixing result](https://github.com/eliottcassidy2000/math/blob/9891eb24e468b0fe3409811ab2de65eb3a561474/research/berggren-four-port-prime-power-collision-depths.md) transports these counts to limiting frequencies of *actual Berggren words*: for finitely many primes choose the desired normalized sign at each, divide its count by p+1, and multiply. It supplies no independence claim on the sparse Fermat spine. At p=17 the ten good charts split 4 positive and 6 negative; at p=41 there are 18 positive, 12 negative and four zero.

This uses [the marked Farey parent chart](https://github.com/eliottcassidy2000/math/blob/e0236d32d9b4a9067b0e0355857d8ee9ed4731b2/research/berggren-farey-four-port-fermat-spine-platonic-curvature.md) to keep the input distinct from the quotient, [the prior normalized scalar-return gate](https://github.com/eliottcassidy2000/math/blob/ad4b13e4d8ba923c86895203cf8a43a0fe467cce/research/witt-scalar-multiple-subfield-norms-divisor-profile.md) to account for the square factors instead of dropping marks, and [the exact characteristic-three elliptic factors](https://github.com/eliottcassidy2000/math/blob/c9e77ae8157a377d468106b405b645c108f9e9dd/research/berggren-characteristic-three-artin-schreier-closure-zeta.md) to separate this orientation curve from the genus-five Galois closure. The elliptic curve here controls one comparison; it is not an absolute shtuka or a Fermat-prime exclusion.

```js
function census(p){
 const mod=x=>(x%p+p)%p,S=new Set(Array.from({length:p},(_,x)=>mod(x*x)));
 const chi=x=>{x=mod(x);return x===0?0:S.has(x)?1:-1};
 let s=chi(-3), good=[0,0,0],ec=1;const f=t=>mod(3*t**4-16*t**3+30*t*t-32*t+27);
 for(let t=0;t<p;t++){
  s+=chi(-f(t));ec+=1+chi((t+1)*(t+2)*(t-3));
  if(t===0||t===1||t===p-1||mod(t*t+1)===0||mod((t-1)**2-2)===0)continue;
  good[chi(-f(t))+1]++;
 }
 const g=p-5-chi(-1)-chi(2), z=(1+chi(-2))*(1+chi(-5));
 const excluded=4*chi(-3)+(1+chi(-1))*chi(2)+(1+chi(2))*chi(-2),a=p+1-ec,D=-a-excluded;
 if(s!==-a||good.join()!==[(g-z-D)/2,z,(g-z+D)/2].join())throw [p,good,z,a,D,s];
 return [p,a,good];
}
for(const p of [7,11,13,17,19,23,29,31,37,41,47,53,61,71,89,101])console.log(census(p));
```

## Exact local obstruction places of the normalized orientation

The torsor has no point over Q₂, Q₅, or the reals, and has a point at every other completion of Q. For p other than 2 and 5, smooth good reduction and the finite-field point on a genus-one curve give a Q_p point by lifting. At five, the reduction is 2(t²+4t+2)² and the quadratic has no root on P¹(F₅) (discriminant 3). Thus every primitive projective parameter produces a nonsquare unit. At two, if exactly one of the numerator and denominator of t is even, homogeneous Q is 3 mod 8, so −Q is 5 mod 8. If both are odd, take the denominator as a unit and use t odd; Q(t) is 12 mod 32. Hence −Q/4 is again 5 mod 8. There is no binary square in either case. The real obstruction was shown above. At t=2, Q=3, so the explicit point with ordinate sqrt(−3) splits the torsor over Q(sqrt(−3)). This one field is the unramified quadratic at both bad finite places, and is complex at infinity. This gives an exact local obstruction profile, not a claim of a Hasse failure.
