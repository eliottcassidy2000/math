# The third jet of optimal two-digit Witt collision ideals

This extends [Ramanujan's monic-divisor dictionary](https://github.com/eliottcassidy2000/math/blob/9ccc80f7fbf253132c337cf8fe087dc98c671940/research/ramanujan-witt-two-digit-collision-optima-monic-divisors.md)
from the second to the third jet. The named ideals are not taken
up to algebra isomorphism.

In characteristic p>=5, take cluster size 3p+a, 0<=a<p.
The minimum quotient dimension keeping the top square-zero read
is 4(a+1). Write d=a+1, e=p-d, t=min(d,e), delta=|d-e|.
Over F_q of characteristic p put

    J = max(0, t-delta-ceil(t/2)),
    n = max(0, t-delta, ceil((2t-delta)/3)).

Then the number of optimal named ideals is exactly

    q^(3t-n) + (q-1) J q^(2t+delta-1).

The t=0 case has one ideal. In contrast to the first two jets,
the answer need not be a pure power of q. At p=11, a=4
(37 slopes), the minimum quotient dimension is 20, but the
number of ideals is (2q-1)q^10. At q=11 this is 544,685,916,621.

## Proof

Use the cited dictionary and interchange the two monic factors
if necessary, so the smaller degree is t and the larger is
t+delta. The complementary factor is unique, so interchanging
them does not affect the count for the original named quotient.
Modulo y^4 write the factors as

    G = x^t + yU + y²B + y³C,
    Q = x^(t+delta) + yV + y²D + y³E,

with corrections of degrees below their respective leading
powers. The coefficient of y forces V=-x^delta U, and the
coefficient of y² forces

    D = -x^delta B + x^(delta-t) U².

For nonzero U write v=ord_x(U). The latter is polynomial iff
delta+2v>=t, and when polynomial it is in the required degree
box. With that enforced, the coefficient of y³ can be cancelled
by C,E exactly when

    -2x^delta U B + x^(delta-t) U³ = 0 mod x^t.

Indeed the C,E terms are x^(t+delta)C+x^t E; their image is all
polynomials of degree <p divisible by x^t. Each solvable right
side has exactly q^t lifts (C,E).

If delta+v<t, the coefficient of B generates the ideal
(x^(delta+v)) in F_q[x]/(x^t). Since 2 is invertible, the
equation is solvable precisely when 2v>=t. This automatically
implies second-jet compatibility. It leaves q^(delta+v) choices
of B. The allowed valuations are ceil(t/2),...,t-delta-1;
there are J of them. For each, the (q-1)q^(t-v-1) choices of U
give exactly (q-1)q^(2t+delta-1) factor pairs after multiplying
by the counts of B and of C,E.

If delta+v>=t, the B term vanishes modulo x^t and the condition
is exactly delta-t+3v>=t. Together these are v>=n. Second-jet
compatibility is then automatic, B is free, and U=0 is included.
There are q^(t-n) choices of U and q^t choices at each of the
next two jets, contributing q^(3t-n). This gives the formula.

As a check, in the quadratic case t=2 this agrees with the
[independent all-upper-digit discriminant formula](https://github.com/eliottcassidy2000/math/blob/c8cfb89a456f78b1b9360e37ad67f1a504d79fbb/research/witt-square-zero-optimal-two-digit-monic-divisor-classification.md).
Direct monic-division enumeration at b=3 for (p,d)=(5,1),(5,2),
(7,1),(7,2),(11,1) gives respectively 125, 3125, 343, 16807,
1331. The theorem counts the finite ambient collision quotients,
not a common frame on a specific Lean witness.
