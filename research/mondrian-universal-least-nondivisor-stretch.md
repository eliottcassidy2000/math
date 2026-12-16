# Universal integer stretch for a distinct-height equal-area shape bank

This refines the [exact divisor law for one marked prototype](https://github.com/eliottcassidy2000/math/blob/4f2bd209876cd0ea7de45e6af26901a48576d09a/research/mondrian-integer-port-divisor-law-and-primitive-rectangle.md). Suppose a rectangular integer layout has equal tile area T and distinct **oriented heights** h_i. The tiles may still collide by swapping axes. An integer stretch by a vertically and b horizontally keeps the layout and equal area, and can repair such collisions. It cannot repair repeated oriented heights, which repeat both dimensions.

## Exact worst-case bound from tile area alone

For T>1 let q(T) be the least positive integer not dividing T and set L(T)=min(T,q(T)). One can always remove every rotated collision with area multiplier at most L(T), by stretching only one axis by L(T). This bound is exactly optimal over abstract equal-area banks of distinct integer heights; it does not assert that a sharp bank occurs in a rectangular dissection.

Each h_i divides T. A pair after stretching collides iff
`a h_i h_j = b T`.
At b=1, a=q(T), equality is impossible by nondivisibility. At a=T, b=1, equality would require h_i=h_j=1, impossible by distinctness. Conversely, take the saturated bank of all divisors h|T. Any a,b with ab<L(T) have a|T,b|T and ab<T. The bank contains distinct h_i=b and h_j=T/a (different since ab<T), so the stretch collides. When T=1 there is at most one distinct-height shape, and multiplier 1 suffices. Thus no ability to split a small multiplier across the two axes improves the universal bound.

The first nondivisor q(T) is a prime power: a non-prime-power would divide T once all its smaller prime-power factors do. Also lcm(1,...,q−1)|T. Since log lcm(1,...,x)=ψ(x)~x by the prime number theorem, L(T)≤(1+o(1))log T. This logarithmic bound, including its leading coefficient, is sharp for abstract banks along T=lcm(1,...,J): here q(T)>J, T>J and log T~J. It is independent of the number of tiles and can be computed without factoring, by testing small integers for divisibility. We do not claim geometric realization of the saturated bank. In the 42-piece example the primitive tile area 20,490,624,000 has first nondivisor 13, so a factor 13 is a bank-independent repair for any distinct-height profile at that area; the marked profile itself needs only factor 2 as proved in the upstream note.

A useful consequence for a prospective same-area shape bank: the collision certificate is an exact multiplicative relation with a fixed middle T, while universal axis repair is a least missing prime-power test. This transfers the primorial budget from capped prime runs, the distinction between supports and named marks in tournament tilings, and split-prime valuation bookkeeping from two-terminal gluing. These are structural analogies; the stretch theorem uses only the displayed pair equation.
