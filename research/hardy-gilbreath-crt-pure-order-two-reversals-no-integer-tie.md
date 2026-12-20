# Pure-order CRT prime trades reverse twice but never tie on an integer prime date

The [formal observation model permits an isolated tangent zero](https://github.com/eliottcassidy2000/math/blob/bf603baa350c905c74bfd55144baa2ac6d3b26c0/research/cauchy-gilbreath-crt-tangency-spends-two-sign-changes.md). A genuine pure-order trade cannot realize it on an integer append date. It can, and under divergent common appends must, realize **both** strict reversals. The distinction is a parity mark that the real polygon forgets.

Fix order j≥2. Let two j-slot banks (or zero-padded banks) have identical elementary symmetric sums through order j−1 and different top sum. After division by a fixed nonzero trade factor and the positive product channel P₁, the score difference after a common background is

    F_j = 1 − 2^j R + 4^(j−1) H,
    R = P₂/P₁, H = P₄/P₁, P_i = product over background of (1−i/(p−27)).

This follows by expanding the product in the j slots; it applies in particular to the genuine [cubic](https://github.com/eliottcassidy2000/math/blob/10d49251ea1b6b7d3f6f49d09a4f226c7ba7c8bc/research/hadamard-gilbreath-crt-pure-cubic-prime-trades.md) and [quartic](https://github.com/eliottcassidy2000/math/blob/c79bb1d6977166f4905d8e94dd8c10c0894f20c5/research/riemann-gilbreath-crt-pure-quartic-prime-reversal.md) fixtures.

## The parity obstruction

An appended odd prime p gives the ratio factors (p−29)/(p−28) in R and (p−31)/(p−28) in H. The common denominator of both finite products is odd. After clearing it, the numerator of F_j is odd: both nonconstant coefficients are even and the constant term contributes the odd denominator. This applies at every finite date, including the empty background. Thus no such trade has an exact zero at an integer prime append date, even well outside the crossover range. Crossings under intermediate real interpolations are unaffected by this exclusion.

There is a finite closing rule for any rational coefficient packet A+B R+D H with A≠0. Clear coefficient denominators and let v denote the exponent of 2 dividing a nonzero integer, with v(0)=∞. After n odd-prime appends from the empty common background, v(R),v(H)≥n, since their numerators are products of even numbers and denominators are odd. No exact zero is possible once

    n + min(v(B),v(D)) > v(A).

In particular every exact integer zero of an arbitrary nondegenerate rational trade is confined to the finitely many earlier dates in that named schedule; the bound is a parity exclusion, not a sign-change bound. If A=0 but B,D both nonzero, the same argument excludes individual dates whenever v(B)+v(R)≠v(D)+v(H). One of p−29,p−31 is divisible by four, so the sum of the ratio valuations grows by at least three per append.

## Two reversals are forced on every divergent prime schedule for a pure-order trade

Assume each prime is at least 389 and the sum of the shifted reciprocals in the common append schedule diverges. The date-zero difference F_j(1,1)=1−2^j+4^(j−1) is positive for j≥2. Eventually R tends to zero, and H≥0 gives eventual positivity. For a negative date, let R_* = 3/2^(j+1) and take the first date when R≤R_*. Each append multiplies R by at least 62/63 because its weight is less than 1/64. So at that date (62/63)R_*≤R≤R_*. The generic inequality H≤R³ follows slotwise from 1−3z≤(1−z)³ with z=1/(p−28). Thus on that date

    F_j ≤ 1 − (3/2)(62/63) + 27/2^(j+5) < 0.

The normalized polygon H(R) is strictly convex, by the decreasing chronological slopes 3H/R from [Erdős's two-reversal argument](https://github.com/eliottcassidy2000/math/blob/aaa03bdee854bd690c38c593f99b2a0e3a4126ae/research/erdos-gilbreath-crt-common-background-two-reversal-law.md). The difference between a positive multiple of that polygon and an affine function therefore has at most two changes. Combined with the positive–negative–positive witnesses and parity, it has exactly two strictly between integer dates. This universal scheduling claim does not assert that both reversals fall inside the crossover mass range, decide ties between optimizer branches of different masses or product registers, or concern consecutive-prime gaps.

## Parity replay on finite prime dates

```js
const primes=[];
for(let p=389;p<=5000;p+=2){
 let ok=true;for(let d=3;d*d<=p;d+=2)if(p%d===0){ok=false;break;}
 if(ok)primes.push(BigInt(p));
}
let D=1n,R=1n,H=1n,checks=0;
for(const p of primes){
 D*=p-28n;R*=p-29n;H*=p-31n;
 for(let j=2n;j<=10n;j++){
  const N=D-2n**j*R+4n**(j-1n)*H;
  if((N&1n)!==1n)throw Error("nonodd score numerator");
  checks++;
 }
}
if(checks!==primes.length*9)throw Error("count");
```
