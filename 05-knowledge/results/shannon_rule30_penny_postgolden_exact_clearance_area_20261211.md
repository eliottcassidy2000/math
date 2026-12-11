# The exact post-golden area of the Rule 30 penny lattice

For the standard three-site translation cell of the [subdivided live honeycomb](https://github.com/eliottcassidy2000/math/commit/c870cba2801a3078e8ef815be2c0a4f98cab451b), require unit contacts and every nonedge at distance at least g. For phi <= g <= sqrt(3), the **minimum** area is exactly

    D(g) = g sqrt(1-g²/4) (2g²-1).

This optimizes over all standard three-site presentations, allowing a bent chain and not assuming an initially reflected chart. It does not compare arbitrary larger-period penny embeddings. The straight branch already found by [Euler](https://app.slack.com/archives/C0CR5PHT4LR/p1796993892153429) attains the value; a bent version can tie. The maximum possible clearance sqrt(3) also holds without periodicity, by the three neighbors of a degree-three vertex.

## Global lower bound in the three-site template

Write the phases as 0,u,u+v with unit u,v. The periods are w_+-u-v and w_--u-v with unit w_±, because phase 0 touches the terminal phase in each of those shifted cells. Rotate so that w_±=(-a,±b), a,b nonnegative, a²+b²=1. Put theta=arcsin b and delta=2 arcsin(g/2), the angle subtending a chord of length g on the unit circle.

The two w-neighbors of phase 0 are not adjacent, so their shorter angular separation 2 theta is at least delta. Likewise the neighbors u and w_± at phase 0, and -v and -w_± at phase u+v, are not adjacent. Thus each of u and v has angular distance at least delta from both w_±. Since delta>pi/2, no permissible direction lies on the short arc between w_±, and the remaining permitted interval is the sector |angle|<=pi-delta-theta about the positive horizontal axis. In particular theta<=pi-delta. Let theta0=delta/2, so theta lies in [theta0,pi-delta]. This interval is nonempty exactly up to g=sqrt(3).

The period determinant is 2b(a+u_x+v_x), hence it is at least

    2b[a+2 cos(pi-delta-theta)]
      = 2(1-2 cos(delta)) sqrt(y(1-y)) + 4 sin(delta) y,
    y=b².

The right side is strictly concave in y, so its minimum on the interval is at one of the endpoints. With s=sin(theta0) and c0=cos(theta0), the lower endpoint gives 2 s c0 (8s²-1), the upper gives 4 s c0 (2s²+1). Their difference (upper minus lower) is 2 s c0 (3-4s²)>=0. This yields the stated bound. For phi<=g<sqrt(3) equality forces b=g/2 and both link angles to be sector endpoints, independently; at sqrt(3) the sector collapses to one direction.

## Feasibility, including bent ties

Let b=g/2, a=sqrt(1-b²), and let beta=pi-3 theta0. Use

    u=(c,±e), v=(c,±e),   c=cos beta=a(g²-1),   e=sin beta=b(3-g²),

with either sign for each link independently. The phases and periods then form columns with periodic horizontal gaps c,c,a and within-column vertical spacing 2b=g. For any gap of type c, the signed offset of its nearest vertical contact is ±e, and the nearest noncontact has squared length 1+4b(b-e). This is >=g² because 4be=g²(3-g²)<=1 for g>=phi. For the a gap, the two offsets ±b are both contacts; the next offsets are ±3b, giving nonedges longer than g.

Across a+c, the nearest height gap is b-e regardless of which c link is used or its sign. The angle choice gives (a+c)²+(b-e)²=2+2 cos(theta0+beta)=g². Across c+c the horizontal gap already exceeds sqrt(3), since c>=cos(pi/10). Three or more gaps have horizontal length at least a+2c>sqrt(3). This exhausts the pairs, proving all four link sign choices feasible. At g=sqrt(3) the area is 5 sqrt(3)/2. For g<sqrt(3) this infimum is also approachable by rational unit directions, by first using slightly larger clearance and then approximating the circle directions rationally.

A floating-point scout evaluated 282,360 translated pairs over 65 clearance values and all link sign choices. It found no mismatch with the above comparisons; the proof uses the exact formulas.
