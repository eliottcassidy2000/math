# The exact target-only moment cutoff for two sparse switches

[The primitive shadow result](https://github.com/eliottcassidy2000/math/blob/66a1419bbf2d3e45b73ce05f9a85582e382e06d5/research/gilbreath-many-shadow-primitive-graded-smith-moment-transport.md) gives the moment order required to see the *full* sparse trade. [The cropped Pascal quotient](https://github.com/eliottcassidy2000/math/blob/0c874c189df383d4d6a4178c159fa11908980d01/research/hardy-gilbreath-balanced-cubic-trade-and-pascal-quotient.md) shows that some nonzero trades cannot affect the desired row. Combining them yields an exact smaller search for switches that matter.

Work over F₂ on a K by J quotient rectangle. The invisible board difference is GQ where G is the primitive shadow generator and deg_x Q<K, deg_y Q<J. Assume the ordinary sum diagonal is among the measured shadows. Let g be the order of G at (1,1), i.e. the number of shadow factors including the two axes. Let B(z) be the filter taking Q(z,z) to the marked diagonal parity difference at raw depth, and set R(z)=B(z)(1+z)^d for target depth d. The observed target is the coefficient window W=[d,L−1], in its original indices (L is the total raw diagonal length). Put N=K+J−1.

Among quotient differences Q with **at most two nonzero coefficients**, ignore all differences whose target is zero. Their exact worst-case first detectable moment degree is g+H*, where H* is the largest element of the following list that passes its test:

- H=0, for a singleton: some shift z^j R, 0≤j<N, meets W in its support.
- H=1,2,4,… with H<max(K,J), for a pair: some shift of (1+z^H)R with 0≤j<N−H meets W in its support.

If none passes, the measured shadows already determine the target on this class of differences. Equivalently at each H test an unshifted support intersection with [d−(N−1−H), L−1]; use R itself for H=0. There are only logarithmically many stride tests. When B(z)=z^a(1+z)^b, the H>0 test is simply whether the interval contains a+e for some binary submask e of b+d+H; the H=0 test uses b+d.

## Proof

A singleton has order zero. A two-monomial Q at coordinates (x,y) and (u,v) has order exactly H=2^min(v₂(x−u),v₂(y−v)), treating v₂(0)=∞. After factoring a unit monomial out in the shifted variables, the first term is a nonzero sum of some of the distinct monomials X^H,Y^H, by characteristic two. Since the generator has nonzero initial form, the first nonzero moment of GQ occurs at total degree g+H.

Join the two coordinates by a path with steps of length H in one coordinate at a time, inside the quotient rectangle. The pair is the XOR of these adjacent length-H pairs; their targets telescope likewise. If the original pair's target is nonzero, at least one such step's target is nonzero. Conversely any visible step has exact order H. If one of the sides is long enough for the step, the lower diagonal indices of steps on that side cover exactly 0 through N−1−H, since sums of two integer intervals have no holes. Each step projects to z^j(1+z^H), giving the test. This argument also shows why a single global max vanishing order on the entire quotient can overprice the target.

## A strict loss, with replay

In a 3 by 7 board with the three standard shadows, K=1, J=5, L=9 and g=3. At depth 3 the filter R is z(1+z)^5. The full two-switch budget is degree 7. But the only stride-four endpoint pair projects to z(1+z)^9, supported at 1,2,9,10, completely outside [3,8]. Stride two gives z(1+z)^7, which hits the observed rows. The exact target budget is therefore **degree 5**, two below the full trade. Direct comparison against all pairs of quotient sites confirmed the general stride test in 1,960 cases: K,J from 1 to 7, all nonzero target depths, and the three menus consisting of the standard shadows plus respectively none, slope 2, or slopes 2 and 3.

The sparse class here is a restriction on **differences between two candidate boards**, not an assumption that any such signed trade can be realized by actual consecutive primes. No prime saturation or leading-wall claim is made.
