# No rational end of the minimum-span four-chart surface stays at bounded scaled deficit

In [Euler's minimum-span four-chart equations](https://app.slack.com/archives/C0CR5PHT4LR/p1796951462240399), fix successive centers c,c+2,c+8,c+10 and write their absolute offsets s,t,v,u:
```
 c=4(t²−s²)−1,   v²=4t²−3s²+3,   u²=5t²−4s²+5.
```
The earlier argument excluded an integer affine-line family. A stronger conclusion is that **no rational-function family over Q approaching a rational place stays within O(H^(1/2)) of the field cap on this center pattern**, regardless of the degree of the parameterization. Here staying within the cap means the genuine cusp charts are evaluated at H=N³ and 3N²−D=O(N^(3/2)); at an unbounded end N→∞. In particular no integer-polynomial family of any degree attains the minimum-span rate. At the *sharp* √15 rate a place of any family defined over Q must have residue field containing Q(√5), and that degree-two requirement is attained by the Pell conic at the level of rational charts. This does not remove the squarefree gate in the integer specialization.

## Leading residues at a rational place

By the cusp inequality, all the offsets are O(√N). Also c∼3N. Thus t²−s²∼3N/4, forcing t unbounded. If s has smaller pole order, the leading units in u²=5t²−4s²+5 would give a rational square root of 5. If s has larger pole order the same equation has negative leading coefficient on the real branch. Hence s,t have the same pole order. Divide by s² and take leading coefficients in the residue field Q. Calling the four leading coefficients S,T,V,U, obtain
```
 V²=4T²−3S²,    U²=5T²−4S²,    S≠0.
```
Euler's homogeneous obstruction gives T/S=±1 (the short proof is recalled below). Hence the leading pole of t²−s² cancels. Consequently c=o(t²), contradicting c∼3N and t=O(√N). This argument uses valuations at the chosen rational place, not polynomial shape or comparing constant terms. It works for an arbitrary curve with a rational branch at its boundary, whenever the entered charts are defined by rational functions there.

## The exact quadratic place needed at the boundary coefficient

The geometry bound on the largest offset, at normalized deficit approaching √15, is (√15/2+o(1))√N. Since (c+10)²−c²=(60+o(1))N and 16(u²−s²) is the same difference, we must have s=o(√N). Then t∼√(3N/4), and u/t→√5. At an algebraic place on a curve over Q, the leading coefficient ratio belongs to its residue field. Thus any such place realizing the sharp coefficient contains √5.

Conversely over Q(√5) set s=1, v=2t and
```
 u=(q+q^(−1))/2,     t=(q−q^(−1))/(2√5).
```
These satisfy the two quadrics and have the required leading ratios at q=∞. The signs −1,+t,−2t,−u yield the cusp characteristic of the sharp Pell construction: among the two larger offsets the largest shallow one dominates the smaller steep one because √5>2. Over Q this is the conic u²−5t²=1, with its two places at infinity of residue field Q(√5). Thus the smallest possible residue degree is exactly two for the rational curve model. Integral specializations are Pell and the [conditional squarefree density](shannon_pollock_four_chart_fibonacci_squarefree_20261211.md) remains a separate arithmetic result.

## Check of the homogeneous obstruction

The leading equations give a point at X=20(T/S)², Y=20TVU/S³ on Y²=X(X−15)(X−16). Translate X by 16 to get z(z+1)(z+16). In the standard [two-isogeny descent](https://math.ens.psl.eu/~obenoist/refs/Silverman.pdf#page=350) the first image has squareclass candidates ±1,±2. For classes ±2, the equation w²=±2a⁴+17a²b²±8b⁴ (simultaneous signs) fails modulo 8 if a is odd, and modulo 16 if a is even and b odd. The dual curve is z(z²−34z+225); its permitted class is positive since the polynomial is negative for z<0. Its candidates are 1,3,5,15. Class 3 forces one of a,b divisible by 3 in w²=3a⁴−34a²b²+75b⁴, then gives 3 mod 9. Thus the two subgroup sizes are at most 2 and 2; the descent rank is zero. Reductions at 7 and 11 have 8 and 16 points, hence the rational torsion has order at most 8. The point at infinity, the three two-torsion points, and the four points at X=12,20 exhaust it. Of its X coordinates, only 20 is nonzero and of the form 20 times a rational square. The X=0 option cannot solve the real homogeneous leading equations with S≠0. This proves T/S=±1 as used above.
