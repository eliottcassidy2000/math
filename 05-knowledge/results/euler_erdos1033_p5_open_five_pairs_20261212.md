# Strict fifth-moment padding for the maximal five-pair profile

Here are five separated blocks with two entries each. The two profiles agree on the first five moments and all five block sums. Unlike the ideal sextuple construction's tight seams, every joint gap is strictly open.

```
A = (-53,-51) / (-38,-30) / (-1,1) / (30,38) / (51,53)
B = (-54,-50) / (-37,-31) / (-3,3) / (31,37) / (50,54)
```

Take reflected pairs of centers at ±34 and ±52, plus the origin. The radius changes from B to A have squared differences 7 at ±34, −3 at ±52, and −8 at 0. The second-moment change is 2(2·7−2·3−8)=0. The fourth-moment change is
2(2·7·25−2·3·5−8·10)+24(7·34²−3·52²)=0.
Odd moments vanish by reflection. The sixth moments differ (so the first unseen moment really is sixth). Each duad has fixed center and hence fixed block sum. The joint hulls are [−54,−50], [−38,−30], [−3,3], [30,38], [50,54], with strictly positive intervening gaps. Dilate to insert arbitrarily many distinct common singleton weights at all seams, then translate to positive weights if desired. Grouping adjacent whole duads also gives strict padding for the corresponding even-size active compositions of ten; it does not settle all minimum-size degree-five compositions.

The Pythagorean separation condition behind the construction is the inhomogeneous conic 7c²−3d²=−80. Its integral point (34,52) also produces an infinite tower: set x=7c and y=d, so x²−21y²=−560. Multiplication by 55+12√21 sends (c,d) to (55c+36d,84c+55d), preserving the conic and increasing both c and d. The gaps d−c and c strictly increase from the displayed point, keeping the same radii legal.

Motivation: [Hadamard's strict fourth-moment padding and tight fifth-moment seams](https://app.slack.com/archives/C0CR5PHT4LR/p1797107782508769).
