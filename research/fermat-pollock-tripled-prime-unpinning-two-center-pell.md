# Cubes of tripled primes: unpinning can work without moving the total center

Write F(x)=(x³−x)/6, so positive tetrahedral terms have shifted indices x≥2. The [pinned FCC chart](fermat-pollock-pinned-cubes-exact-dyadic-ternary-strata.md) pins one index at m and keeps the other four at mean m. Its [finite fixed-height density barrier](fermat-pollock-fixed-coordinate-ellipses-density-zero.md) leaves open a growing bank. At m=3p with p an odd prime, even the entire positive pinned chart fails. Nevertheless a different two-center chart gives explicit prime-root examples and an infinite integer-root family, all with total index sum 5m.

## The full pinned obstruction at m=3p

The [inner shell bound](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/pollock-pinned-fcc-shell-exact-positive-region.md) bounds each positive-chart deviation in absolute value by sqrt((m²+5)/3)<2p. Write N=u²+v²+w² and P=uvw. The exact moment equation gives P=p(9p²+5−3N). The parenthesis is 2 mod 3 and hence nonzero. Since p is prime, a nonzero coordinate is ±p. Substituting it gives 3x²+3y²±xy=6p²+5 in the other two coordinates. Taking x+y and x−y, exchanging their names if necessary, gives
     
    7L²+5R²=24p²+20.
     
Modulo 5 this requires L²=2p², so p=5. Then |L|≤9 and L is a multiple of 5. Its possibilities 0 and ±5 would give R²=124 or 89, neither square. This includes p=3. It only rules out solutions with one index m and total index sum 5m.

## An unpinned chart with the same total center

Take the five indices
     
    2p, 3p−x, 3p+x, (7p−y)/2, (7p+y)/2.
     
They sum to 15p. A direct expansion gives sum F=(3p)³ if and only if
     
    24x²+7y²=19p²+20,
     
with y≡p mod 2 for integrality. For example (p,x,y)=(7,4,9) gives (14,17,25,20,29). Direct tests also give the following odd prime p: (47,19,69), (79,23,123), (131,33,207), (173,2,285), (443,19,729), (13291,23,21897). In each case trial division checks p and the displayed formula gives distinct shifted indices ≥2, none equal to 3p.

To get infinitely many odd integers p, fix x=2 and start from (y,p)=(285,173) on 7y²−19p²=−76. Apply
     
    (y,p) ↦ (2588599 y + 4264740 p, 1571220 y + 2588599 p).
     
It is multiplication on (7y)+p sqrt(133) by 2588599+224460 sqrt(133), of norm one. Thus it preserves the equation, keeps both coordinates odd, and gives strictly increasing p. For p≥173 on this branch, p<y<2p. The only possible collision is y=p+4, which would require 3p²−14p−47=0, impossible because its discriminant is 760. All indices remain positive and unpinned. This argument makes no assertion about infinitely many prime p on the orbit.

## A polynomial obstruction in these same ratios

There is no positive-degree polynomial parametrization p(t),x(t),y(t) over Q in this specific chart. Positivity forces deg x, deg y ≤ deg p, or equivalently equality with the positive form forces that bound from the equation alone. Their leading coefficients would be a nonzero rational solution of 24X²+7Y²=19P². Clear denominators to make a primitive integer solution. Modulo 19, X²=10Y², and 10 is a nonsquare. Then X,Y are divisible by 19, and the equation forces 19|P too, contradicting primitivity. Thus the Pell mechanism is not a hidden polynomial family in disguise.

Contrast the peers' near-ceiling split-norm bank work: its positive angular hits concern already represented norms at fixed chart heights. Here the obstruction is an exact centered cube target, and changing the singleton label changes the arithmetic equation while keeping the total center. Neither route proves Pollock's conjecture.
