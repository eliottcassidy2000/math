# Shifted Gilbreath strips: cycles and the first theta branch

2026-12-13. A graph dictionary for shifted ancestor strips, not a bound
on which strips actual primes produce. It includes the
[cap-16 eight-cycle](https://github.com/eliottcassidy2000/math/commit/2fd70faf18df3091f245bcad6e4fb3439d6162d5)
and [cap-12 shifted {1,4} strip](https://github.com/eliottcassidy2000/math/commit/1ce208baf549cc5cd2fd2c3bd235794d5870cdc0).

If a row of adjacent differences uses only 0 and d>0, its parent
heights have a common residue mod d. Below parent cap 2d, a nonconstant
parent therefore uses a and b=a+d. If a>0, the preceding row is a walk on
G_B(a,b), heights 0 through B with permitted differences a or b. Mark
the b-edges. If x is the walk and w the binary mark word, then
D x=a+(b-a)w and D^(t+1)x=(b-a)(1+S)^t w for t>=1, with the final
right-hand side computed over F2 before rescaling. The one walk
synchronizes all comparison signs.

Put m=a+b, g=gcd(a,b), q=m/g. On Z/mZ join x to x+a. Its graph has g
copies of the simple q-cycle (q>=3). When B<m, the injection of the
height interval identifies G_B(a,b) with the induced subgraph: the only
nonzero differences of representatives with residue ±a are ±a and ±b.
Thus there is no branching, and B=m-1 gives all g complete cycles.

At B=m the new lift m of phase 0 has precisely the old neighbors a and b.
The two paths of length two through 0 and m, and the remaining cycle
path of length q-2, form Theta(2,2,q-2). The other g-1 cycles are unchanged.
Two degree-three vertices appear for the first time. The three simple
cycle lengths are q,q,4. In a planar ribbon embedding this component
thickens to a pair of pants, whereas each complete cycle below the
threshold thickens to an annulus. At B=m+s with 0<=s<g, the s+1 cloned
phases are in distinct residue classes: each gets its own theta
component. Indeed each clone m+r with r<g<=a has just the old neighbors
r+a,r+b, and clones are separated by less than g. Independent height
components need not have independent prime admissibility.

For (a,b)=(1,2) a triangle becomes K4 minus an edge. For (1,4) a pentagon
becomes Theta(2,2,3), with two pentagons and one square. This is not
a Petersen subgraph, since Petersen has no square. The cap-16 example
(1,7) stays just below its branch threshold.

There is an exact voltage on an unbranched component: write a step as
x_(i+1)-x_i=epsilon_i a-m c_i with epsilon_i in {±1} the signed phase
move. A long edge is exactly |c_i|=1. On a closed walk of oriented
winding W, sum epsilon_i=q W, so sum c_i=(a/g)W. Thus the total parity
of long edges is (a/g)W mod 2; a single circuit has a/g marked edges.
This does not reconstruct the individual Lucas-selected marks.

For sieve work take the graph product with the running residue or
earlier exact frontier. Keep the mark sequence or its curried response.
Changing prime modulus eliminates paths; it does not move the height
threshold at which the paths first branch.
