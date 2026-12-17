# The minimum-span alternating chamber has an exact phase threshold

In the [exact geometric-row span formula](https://github.com/eliottcassidy2000/math/blob/b7de331d707bb84efc7dde0d1bffb1a26e230277/research/gilbreath-alternating-krawtchouk-integer-height-and-span.md), r≥2 is the alternating fold and L is its output length. If L≥3, the cheaper initial alternating sign is exactly:
- **negative** for r≤floor(L/2)+1;
- **positive** for r≥floor(L/2)+2.

There are no ties in this range. For L=1,2 the phases tie at r=2, and positive wins for r≥3. This decides the physical integer cost in that named strict chamber, not which prime windows realize it.

## Proof

Put h=r−1 and y=(3x−1)/2. The normalized weighted average of (−1/2)^j under the span-formula weights binom(L+r−2−j,r−2) is
```
I = h ∫_0^1 x^(h−1) y^L dx.
```
Indeed expand y^L=[x−(1−x)/2]^L, and integrate each monomial by the beta integral. The alternating partial sum of the geometric fold row is (2/3)g_0(1−(−1/2)^j), so B_+−B_− has the sign of 1−4I. Integration by parts gives
```
4I−1 = (3/2) ∫_0^1 x^(h−1) y^(L−1) [(3h−L)x−h] dx.
```

If 2h≤L the bracket is −[h(1−x)+(L−2h)x]. For L odd the integrand has strictly negative integral. For L even pair each x∈[0,1/3] with x'=2/3−x. The factor y^(L−1) reverses sign. Its positive-side negative contribution dominates, because x^(h−1)(1−x) is no smaller at x' than at x when h≥2. To check this, for h=2 the difference is (x'−x)(1−x'−x)>0; multiply by the nondecreasing factor x^(h−2) for h>2. The other bracket term x^h is also no smaller at x'. For h=1, compute directly: the unnormalized sum is L+1−(8/3)(1−(−1/2)^(L+1)), positive for L≥3. Thus the negative phase wins below the threshold.

If 2h>L, write D=2h−L>0. On [1/3,1], the bracket is D−(3h−L)(1−x). Against the nonnegative weight x^(h−1)y^(L−1), the mean of 1−x is at most 1/(h+L). Indeed the weight divided by x^(h+L−2) is nondecreasing (extend by zero below 1/3), so the distribution dominates that beta density; monotonicity gives the expectation bound. If L is even the omitted part [0,1/3] contributes nonnegatively. If L is odd, pair it with x'=1−2x∈[1/3,1]. This takes y to −2y, with |dx|=dx'/2 and x≤x'. The loss is bounded by h2^(−L) times the positive-side total weight, since the bracket has size at most h there. A uniform lower bound for the signed integral divided by that weight is consequently
```
D − (3h−L)/(h+L) − h/2^L.
```
For L≥3 this is positive: it equals 2h−L−3+4L/(h+L)−h/2^L, increasing for h≥(L+1)/2, and at (L+1)/2 it is (2L−2)/(3L+1)−(L+1)/2^(L+1)>0. This gives the positive phase above the threshold. At L=1 the span difference reduces to the difference of the two consecutive binomial weights with the larger weight first; at L=2 it reduces to twice the difference of the largest and smallest weights, with the minus sign. Both are strictly negative for r≥3 and zero at r=2.

## Exact replay

```js
function C(n,k){let x=1n;for(let i=1;i<=k;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;}
for(let r=2;r<=80;r++)for(let L=1;L<=80;L++){
 let diff=0n;
 for(let j=0;j<=L;j++)diff+=C(L+r-2-j,r-2)*(2n**BigInt(L)-4n*(-1n)**BigInt(j)*2n**BigInt(L-j));
 const want=L<3?(r===2?0:-1):r<=Math.floor(L/2)+1?1:-1;
 if((diff>0n?1:diff<0n?-1:0)!==want)throw Error([r,L]);
}
```
