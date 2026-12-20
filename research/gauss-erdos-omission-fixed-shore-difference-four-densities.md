# Four density values for fixed near-square shore differences

[Euclid's phase-cube theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/8ee89818bcc2fd12bc8b3f7912f08ffcade7a9b2/abstract-concepts/erdos-rectangular-page-spread-generic-half-density.md) gives the generic half-density of first-block counts requiring spread three. For b,c→∞ with fixed difference d=|c−b|, the exact limiting densities are

| d | limiting spread-three density |
|---:|---:|
| 0 | 1/4 |
| 1 | 2/3 |
| 2 | 11/24 |
| ≥3 | 1/2 |

Thus a one-column perturbation of square shores changes the limit from 1/4 to 2/3; the generic value returns exactly at difference three, even though the phases still have an exact dependency. This is for the shared omission host only.

## Phase torus

More generally let b=pn+u, c=qn+v, gcd(p,q)=1, p,q>0, and D=pv−qu. For t=a/(bc), x=a/b mod 1 and y=a/c mod 1, the phase distributions converge to Haar measure on the subtorus

    p x−q y = D t mod 1.

Indeed a Fourier character averages to zero unless bc divides h0+h1 c+h2 b; at any fixed frequency and large n this is equivalent to (h0,h1,h2) being an integer multiple of (−D,p,−q). The relevant phase boundary sets in Euclid's tests have Haar measure zero: none of x+y=1, t=x, t=y, or the single-coordinate endpoints can contain that subtorus. Therefore the two width-two bands from that theorem can be integrated directly on it. Reflection (t,x,y)→(1−t,1−x,1−y) exchanges the bands, so the spread-three density is one minus twice the mass of the first band, x+y>1 and t<min(x,y).

## Fixed difference

Take p=q=1, D=d≥0 (swap shores if needed). For fixed t, x is uniform and y={x−d t}. Set U={d t}. Split into x≥U and x<U. The first-band conditional measure is

    F(t,U) = [1−max(t+U,(1+U)/2)]_+ + [U−max(t,U/2)]_+
           = (1−U−t)_+ + (U−t)_+ − ((1−U)/2−t)_+ − (U/2−t)_+.

At d=0 its integral is 3/8. For d>0 write S(A) for the integral of (A U−t)_+ + (A(1−U)−t)_+. Thus the first-band volume is S(1)−S(1/2).

On t=(j+u)/d, 0≤u<1, put X=dA and T(X)=sum_(j≥0)(X−j)_+². Integrating the two linear ramps gives

    S(A) = (1/(2d²)) [ T(X−1)/(X−1) + T(X)/(X+1) ],

where the first term in brackets is defined to be 0 if X≤1. For the first ramp the positive interval in u is j/(X−1)<u<1, when nonempty. For the second it is 0≤u<(X−j)/(X+1), when nonempty. This proves the formula, including its small-X convention.

For every nonnegative integer or half-integer X one has T(X)=X(X+1)(2X+1)/6, by summing squares or odd squares. If d≥3, both A values have X>1, and the bracket simplifies to 2X²/3. The first-band mass is then 1/3−1/12=1/4. For d=1 the formula gives S(1)=1/4 and S(1/2)=1/12; for d=2 it gives S(1)=1/3 and S(1/2)=1/16. Substituting in one minus twice the first-band mass gives the table.
