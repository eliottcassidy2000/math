# Two-width reset collisions on any rational geometric progression first occur at mass nine

[Weil’s census](https://github.com/eliottcassidy2000/math/blob/63e29318967da1c64599e7db8bc6782f027fa612/research/weil-gilbreath-smallest-two-width-reset-histogram-collisions.md) gives a seven-entry collision mixing the bases 2 and 3. If all four distinct widths lie on just **one** rational geometric progression with arbitrary ratio >1, there is no collision below nine entries. At mass nine the only pattern, up to scaling and exchanging the sides, is one D and eight 4D versus five 2D and four 8D. There is no restriction on the largest width or the exponents.

Let the ordered widths be D,Dr^i,Dr^j,Dr^k with 0<i<j<k, after removing the common initial factor. The differences of the two histograms must alternate in sign. Indeed the three moment functions on t=1/width are 1,t,t log t. A signed measure supported on at most three points cannot annihilate all three, by strict convexity. On four points, a sign pattern with at most two changes is separated by a linear function, or by t log t minus the secant through two points in the sign-change gaps, with an overall sign chosen to match. Thus the nontrivial difference can be encoded by P(X)=a−bX^i+cX^j−dX^k with a,b,c,d positive integers. Equal masses and equal first two reset coefficients are exactly P(1)=0, P(1/r)=P'(1/r)=0. This follows by factoring out D in the reciprocal sum and log D in the logarithmic moment.

Write r=A/B in lowest terms. By the primitive-factor lemma (AX−B)^2 divides P in Z[X], so A² divides d. In mass m≤9, d≤m−1≤8, forcing r=2. Moreover
```
a = (j−i)b/(j·2^i) − (k−j)d/(j·2^k)
c = 2^j (b/2^i − a) + d·2^(j−k).
```
The first identity forces b>j·2^i/(j−i)>2^i. Thus d=4 (d=8 would leave b≤1) and b≤5, i≤2.
- If i=2, b=5 and j>10 by b>4j/(j−2). The second identity requires a=1 and then c>2^(j−2), impossible since c≤8.
- If i=1 and b=3, a=1 and c=6 from the mass identity. The first inequality excludes j=2; the second equality then forces j=3,k=4. These values fail P'(1/2)=0 since 3·6/8≠3/2+4·4/16.
- If i=1 and b=4, a=1, since a<b/2. The first inequality forces j≥3, hence c>8, whereas c=7.
- If i=1 and b=5, a is 1 or 2. For a=2 the required c=7 cannot equal 2^(j−1)+4·2^(j−k): for j≤3 the latter is at most 6, and for j≥4 it exceeds 8. For a=1, c=8 forces j=2 and k=3. The polynomial is (1−X)(1−2X)^2, so this case succeeds.

As b>2^i also excludes b≤2, this exhausts m≤9. The seven-entry mixed-prime example is therefore not just a shorter search hit: no single rational geometric progression could produce it. This is about abstract width histograms; it makes no claim that a witness is realized by an actual tape.
