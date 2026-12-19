# A conic family of weight-optimal order-five stencils

The Slack reflection example `(-8,-7,1,5,9)` is not isolated. It lies on a rational conic giving infinitely many primitive ten-site order-five logarithmic stencils. This is a witness construction, not an unconditional solution to Erdős 367 or 935.

Use the five-element list D = (−(15h+u)/2, −(15h−u)/2, (6h−v)/2, (6h+v)/2, 9h). Its sum is zero. Its cube sum vanishes exactly when 5u²−2v²=−27h², by the identity 4[(S+w)/2 cubed + (S−w)/2 cubed] = S³+3Sw². Reflection makes the power sums at orders 0,2,4 agree automatically; vanishing at 1,3 therefore gives order at least five.

Normalize h=1. The line v=4+t(u−1) through (1,4) has second intersection
```
u = 1 + (16t−10)/(5−2t²)
v = 4 + t(u−1).
```
At t=5/8 it recovers the seed. Rational t sufficiently close to 5/8 yields ten distinct reflected nonzero sites by continuity, and a nonconstant u yields infinitely many similarities. Clear denominators (including the halves) and divide by the gcd of the five addresses. Distinct normalized u on a small one-sided interval distinguish the resulting primitive configurations: the address near normalized 9 uniquely identifies the scale, and the order of addresses near −8 and −7 fixes u. As a second example take (h,u,v)=(9,5,34), giving (−70,−65,10,44,81).

Newton identities certify *exact* order and optimal weight, even allowing repeated addresses: two equal-cardinality integer multisets of weight at most four with equal first four power sums must coincide. The same uniqueness at weight five and power sums through five rules out an accidental higher-order zero for our disjoint reflected banks. Thus five is the least possible weight per side among nonzero order-five fixed stencils, with no restriction on offsets. For positive n beyond all offsets, the two products over n+D and n−D differ by a nonzero constant: the monic coefficients through degree one agree, and the constant terms don't. Equivalently their logarithmic difference has exact order n⁻⁵.

Scope: a smaller witness weight generally uses a larger physical span. The arithmetic cost of that span, and the abc assumption in the linked proof, are not removed by this construction.
