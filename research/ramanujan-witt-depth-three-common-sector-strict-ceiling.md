# The depth-three Witt carry cannot attain its slope in two sectors

Fix a prime p and 2≤e<p, and use the actual local tests at depth three (m=2). Weight each coordinate at Witt index j by p^j, and write w_i for raw t-order, so that the threshold g in w530030 is p²g. For any nonzero weighted homogeneous polynomial P of positive degree D and any two distinct sectors i,j,
```
min(w_i(P), w_j(P)) < (e−1/2)D.
```
In particular, at p=5, e=2 and D=50, the extra named coordinate attains raw order 75 in its own sector, but **no** nonzero polynomial of degree at most 50 passes raw order 75 in even two sectors. This is an obstruction for the actual local intersection, before imposing the separate slot caps; it is not an estimate of the full certificate dimension at its specified parameters.

## Source and proof

The [depth-three single-sector normal form](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8383e2be21273facf92cdd0b1a78efcfe56d2db1/sources/heraclitus-original-witt-depth-three-local-normal-form.md) gives basis monomials U0^a U1^b U2^d R^f V^alpha with 0≤b<2p, where R=U0^(p²) U2−c U1^(2p), c=binom(e,2)/e². Its weights (degree,raw order) are (1,e), (p,(e−1)p), (p²,(e−2)p²), (2p²,(2e−1)p²) respectively, and (p^j,0) for V_j. Vanishing is the minimum over nonzero coefficients in this basis. This applies to [the original local tests](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M01690.lean#L27-L44); the [original sector matrices](https://github.com/Deicyde/alpoge-dec14/blob/97456339/Arithmetic/project-13/src/P/M34780.lean#L14-L37) send (X,Y) to (X,Y), (Y,X), or (X−Y,Y), with Witt subtraction in the third case. Thus their collapsing first coordinates L_i are X0, Y0, X0−Y0. All charts share the same total grading.

1. For a homogeneous Q not divisible by L_i, at least one of its normal basis terms has a=0. Every such term has raw slope at most M=e−1/2, with equality possible only for powers of R. Consequently w_i(Q)≤M deg Q. If equality holds and Q has positive degree, Q mod L_i is a nonzero scalar times U1^(2pf), with deg Q=2p²f. Indeed, reducing R modulo L_i replaces it with −c U1^(2p), and the remaining a=0 basis terms can meet the slope only if they are powers of R.
2. Factor P=L_i^a L_j^b Q, with a,b maximal and A=a+b. The other sector’s linear form has raw order zero: in each chart it has a nonzero component of the noncollapsing first coordinate. By additivity of the substitution valuation,
```
w_i(P)+w_j(P) ≤ eA+2M(D−A) = 2MD−(e−1)A.
```
So reaching M D in both forces A=0 and equality in step 1 twice.
3. Restrict both equalities to X0=Y0=0. At that locus the second coordinates of the three collapsing slots are X1, Y1, X1−Y1: the Witt carries involving index zero vanish. The two equalities give proportional nonzero powers of two distinct linear forms in the free variables X1,Y1. This is impossible (their zero lines are distinct). This proves strictness.

The bound also applies to nonhomogeneous P with a degree cap D and a common positive raw threshold ≥M D: the local filters preserve the total grading because their no-cancellation bases are homogeneous in that grading. Check each nonzero homogeneous part; a degree-zero part has raw order zero.

## Exact sharp edge for one sector

For comparison, in a single sector impose degree ≤D and raw order ≥eD−B, where B is a nonnegative integer. Remove the U0 padding and record the unfilled degree as a slack variable of degree one. The non-U0 letters U1,U2,R,V_j,slack have deficit costs p,2p²,p²,ep^j,e respectively. Write N(B) for the greatest degree used by these letters at deficit at most B. Then
```
N(B)=2p² floor(B/p²) + p floor((B mod p²)/p) + floor((B mod p)/e).
```
Here R has degree-to-deficit ratio 2; every other letter has ratio at most 1. Decreasing the maximal number floor(B/p²) of R copies loses at least p² of degree before using the remaining deficit, so cannot be optimal. The leftover budget r<p² is optimally spent on floor(r/p) U1 copies (which respect b<2p), then slack or V0. For the final optimization, any other affordable letters have cost e times their degree; replacing a maximal U1 by an e-cost letter cannot increase degree. Each tuple of the six letters already has a unique U0 padding whenever its degree fits. Thus N(B) is the first cap achieving the stabilized count. The stabilized dimension is
```
[z^B] 1/((1−z)(1−z^e)^2(1−z^(ep))(1−z^(ep²))(1−z^p)(1−z^(p²))).
```
The bounded U1 sum cancels the U2 denominator. At B=p² the unique tuple newly admitted at D=2p² is one copy of R. The two-sector result explains exactly why this additional direction cannot be promoted to a common direction at the same slope.

## Transfer and next test

The [marked-read atlas, A05](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/2026-12-12-shannon-marked-reads-and-common-witnesses.md) separates local chart counts from an actual joint extension. Here the precise common comparison is reduction modulo the intersection of the two named degree-one walls, not equality of single-sector counts. The [signed-spacing Gilbreath comparison](https://github.com/eliottcassidy2000/math/blob/c4ceb934336936f9da94fd3bb5de56fc460ec5ff/research/heraclitus-gilbreath-signed-overlap-density-order-comparison.md) similarly requires transporting both counts to the same signed coordinate before reading overlap, but its density result does not imply this obstruction. A useful next test is to keep several deficit layers, project them into the same wall intersection and compute the first nonzero common layer; strictness alone does not determine how far down it lies. No Lean build or global shtuka comparison is claimed.
