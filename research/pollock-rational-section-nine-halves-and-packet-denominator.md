# Tightening the coefficient cutoff for rational Pollock sections

[Heraclitus's cutoff](https://github.com/eliottcassidy2000/math/blob/4c0811cb61ec1f8e0ce3df6289b79b7322b2202f/research/heraclitus-pollock-rational-section-quadratic-correction-cutoff.md) is degree-independent. For presentation height H, the constant 16 can be replaced by **9/2** at quadratic order, and there are actual proper corrections as far as **(7H²−3H)/2**. For the full pinned packet, a separate integral divisibility improves the sufficient bound from O(H²⁴) to **O(H¹²)**. These are bounds on fixed rational formulas, not on Pollock solutions.

## Single index

Let P,Q have integer coefficient height at most H≥1, let x be a positive integer with Q(x)≠0, and assume P(x)/Q(x) is integral in [1,2x]. If

    x > (9/2) H² + H + 1,

it must agree at x with the polynomial part, whose degree is at most 1.

In a normalized polynomial evaluation the magnitude of the tail is at most H/(x−1). Thus at this x the leading terms determine the sign, and the ratio differs in absolute size from its leading monomial by at most factors 3/5 and 5/3. (Both normalized tails are smaller than one quarter of the absolute leading coefficient.) The degree difference must be 0 or 1: a gap ≤−1 puts it below 1 and a gap ≥2 puts it above 2x. Take positive leading coefficients a,c of Q,P respectively. For degree gap 1, the upper bound 2x in fact gives c−2a≤3H/(x−1)<1, hence **c≤2a**.

For equal degrees the cleared remainder aP−cQ has coefficient height at most 2H² and must vanish at this x, since it is divisible by Q(x) yet smaller in absolute value. In the degree-one case write b,e for the next coefficients of P,Q and v=ab−ce. The cleared remainder is

    R = a² P − (ac X + v) Q,   deg R < deg Q.

A constant Q has no remainder. Otherwise each coefficient of R has absolute value at most aH(a+c+H+cH/a). To optimize this, put t=a/H and z=c/H. Then z≤min(2t,1) and the scaled parenthesis is t+z+1+z/t. For t≤1/2 this is at most 3+3t; for t≥1/2 it is at most t+2+1/t, whose maximum on that interval is at an endpoint. Thus all remainder coefficients are at most (9/2)aH². Summing the geometric tails gives

    |R(x)/Q(x)| ≤ [(9/2) H²]/[x−1−H/a] < 1.

But Q(x) divides R(x), by integrality; hence R(x)=0.

For a larger lower example, take odd H≥3 and

    a=(H+1)/2,  P=H X²−H X+H,  Q=a X+H,
    x=(7H²−3H)/2.

The cleared remainder is a²H+aH²+H³=Q(x). Since gcd(a,Q(x))=gcd(a,H)=1, Q(x) divides P(x). Positivity and P(x)<2xQ(x) follow directly (the latter difference is x²+3Hx−H). The proper correction is exactly 1/a², not zero. No sharp leading constant between 7/2 and 9/2 is claimed.

## The full packet uses one less denominator power per index

For a pinned packet, the four free indices obey ℓ_i(m), where ℓ_i is the polynomial part at any m beyond the single-index cutoff. In the degree-one case integrality of ℓ_i(m)=(a_i c_i m+v_i)/a_i² forces a_i|v_i. Thus it actually has presentation

    ℓ_i(X) = (c_i X + b_i')/a_i,   |c_i|≤H, |b_i'|≤3H, 1≤a_i≤H.

Equal degrees and constant Q also have this form. Let D=∏a_i. Each coefficient of Dℓ_i is bounded by 3H⁴ (the other three denominators contribute at most H³). The equation of index sum or the cubic equation must give a nonzero polynomial, by [the 5-adic affine obstruction](https://github.com/eliottcassidy2000/math/blob/aed63613885b111f7f3f5e61c6a727fbdaa311b8/research/hadamard-pollock-pinned-affine-five-adic-obstruction.md). Clear the former with D or the latter with D³. The cleared cubic is the sum of four (Dℓ_i)³ minus D² times their sum, with the remaining contribution −D³(5X³+X). Its coefficient height is below 350H¹². Strip initial powers of X: a nonzero positive integer root divides the first nonzero coefficient. This gives the universal bound m≤350H¹², including the m below the single-index cutoff. It does not apply to the auxiliary square-root coordinate in the Pell solutions or to growing coefficient height.

An integer replay for the lower family:
```js
for(let h=3n;h<1000n;h+=2n){
 const a=(h+1n)/2n,x=(7n*h*h-3n*h)/2n,p=h*(x*x-x+1n),q=a*x+h;
 const v=-(a+h)*h;
 if(p%q||p<=0n||p>2n*x*q)throw Error("band");
 if(a*a*p-(a*h*x+v)*q!==q)throw Error("proper contribution");
}
```
