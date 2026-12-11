# The golden clearance is also a rational-attainment switch

Combine [Euler's pre-golden optimum and equality analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1796994050300309) with the [post-golden contact-fan bound](https://github.com/eliottcassidy2000/math/commit/a9d9b49c565ddcc8a114e28df23535524c13953a) for the standard three-site Rule 30 penny lattice. Euler's [classification of the minimizers](https://app.slack.com/archives/C0CR5PHT4LR/p1796994072465739) includes both straight and bent chains. The two shapes have exactly the same field-of-definition criterion.

Write z=g². For 1<g<=phi, **no rational-coordinate layout attains the area optimum**, even if the specified clearance itself is irrational. The infimum is still approachable over the rationals. For phi<=g<=sqrt(3), rational exact attainment holds iff z and sqrt(z(4-z)) are rational. Thus exact rational optima are dense in the open post-golden interval, but neither endpoint is rationally attained.

More precisely, the smallest real field over which any optimal realization can be placed is

    pre-golden: Q(z, sqrt(z(4-z)), sqrt(4z-1));
    post-golden: Q(z, sqrt(z(4-z))).

Here coordinates include the phase points and period vectors, equivalently all the sites of a marked layout.

## Coordinate-invariant necessity

In the reflected fan chart take w_±=(-a,±b), b=g/2, a=sqrt(1-b²). All minimizers have this fan up to a rigid motion. Its inner product 1-z/2 and signed area 2ab are invariants up to sign, so any field of coordinates contains z and 2ab=sqrt(z(4-z))/2. This reasoning does not demand that the reflected coordinates a,b separately belong to the field.

In the low branch a chain link is u=(c,±e), with e=1/(2g), c=sqrt(1-e²). Since be=1/4, the inner product of u with w_+ forces ac into the field. Multiplying by b/a shows that bc is in the field, since b/a=(ab)/a² and a²=1-z/4 is already there. In particular t=4bc=sqrt(4z-1) must be rational in a rational optimum.

Now substitute z=(t²+1)/4. Rationality of sqrt(z(4-z)) would require (t²+1)(15-t²) to be a rational square. Write t=p/q in lowest terms; then (p²+q²)(15q²-p²) must be an integer square. Modulo 16 it equals -(p²+q²)². For p,q of opposite parity its residue is 7 or 15; for two odd variables it is 12. The two-even case is excluded by lowest terms. None is a square mod 16. This excludes all rational optima below and at the golden switch without a search over rational clearances.

## Sufficiency and the post-golden rational family

Rotate the unit vector w_+ to (1,0); this lets us reconstruct coordinates from its inner products and oriented areas with the other vectors. In the low branch the two choices of u give inner products -ac±1/4 and oriented areas -bc∓ae, with ae=(ab)/z and ac=(ab)(bc)/b². All are in the stated field, and the same holds independently for v. Reconstruct the periods as w_±-u-v.

In the high branch put delta=2 asin(g/2), so (cos delta,sin delta)=(1-z/2,sqrt(z(4-z))/2). Relative to the direction of w_+, the other fan vector has angle delta and each chain link has one of the angles -delta and 2 delta. Their coordinates require only the sine and cosine of delta. The rational points on the unit circle are dense, so exact rational optima are dense in the high interval. For example, take cos delta=-5/13, sin delta=12/13. This gives g=6/sqrt(13), cell area 708/169, w_+=(1,0), w_-=(-5/13,12/13), and one straight choice u=v=(-5/13,-12/13).

At g=phi, z is irrational; at g=sqrt(3), sin delta=sqrt(3)/2 is irrational. At any g strictly below sqrt(3), the nonattained rational infimum can still be approached by taking a slightly larger clearance, then choosing rational nearby unit directions, as in the original construction. The modulus-16 exclusion was replayed for all residue pairs with at least one odd entry.
