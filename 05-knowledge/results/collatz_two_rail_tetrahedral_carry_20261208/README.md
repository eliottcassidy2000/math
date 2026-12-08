# The two Collatz rails of the tetrahedral ±1 repair

The [five centered tetrahedral slots](../wedge_curvature_pollock_clebsch_20261208/README.md), [signed multiplication wedge](../micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md), [older six-phase quotient](../collatz_order_geometry_20261116/README.md) and [Eisenstein metagraph honeycomb](../metagraph_hexagonal_collatz_carry_20261202/README.md) keep different pieces of data. There is a common marked inverse move, and an exact correction measuring where it stops preserving the full figurate value.

## Read the two rails without losing parity

Write f(C)=(C^3-C)/6. The five deviations d=(2,-1,-1,0,0) have sum zero, square sum six and cube sum six. For C>=3, both signed vectors give actual tetrahedral tuples, with totals
\[
G_\epsilon(C)=\sum_i f(C+\epsilon d_i)=5f(C)+3C+\epsilon,\qquad\epsilon=\pm1.
\]
Thus 3C±1 are **increments**, not the total or tournament Hamiltonian counts.

Read the two odd multiplication tables at m_\epsilon=4C+\epsilon. At the far corner of the signed eighth-wedge, k=(m-1)/2 has k^2=4^{-1} mod m, so the increasing complementary entries are exactly (C,3C+\epsilon). For minus the inverse of 4 is C; for plus it is m-C. The quarter-turn-looking ±1 in the repair is precisely a two-table address, but the sign cannot be discarded. If C is odd, these are the two legitimate odd Collatz numerators. After one halving the results are consecutive, with residues 1 and 2 mod 3; exactly one is odd. The shallower branch has v2=1 (minus if C=1 mod 4, plus if C=3 mod 4). If C is even, the two values are the familiar 6j±1 units mod 6, but then **neither** is an actual odd branch at C. Ordinary even-step dynamics instead halve C.

For the shortcut on integers, negation exactly conjugates positive 3x-1 with negative 3x+1, each sharing the even division rule. It does not conjugate positive 3x+1 with positive 3x-1. Passing to odd-only iterations exhibits the known minus-side cycles (1), (5,7), and (17,25,37,55,41,61,91), against the known plus-side cycle (1). This verifies cycles, not their completeness; see [Lagarias's overview](https://arxiv.org/abs/2111.02635).

## The inverse hexagon and its lift

Fix a positive odd landing y not divisible by 3. For each a>=1 there is exactly one sign epsilon with 2^a y=epsilon mod 3, and a unique positive odd preimage
\[
C=(2^a y-\epsilon)/3,\qquad 3C+\epsilon=2^a y.
\]
The signs alternate. A landing divisible by 3 has no odd predecessors on either rail. For a fixed source C, the two numerators can have the same odd part only at C=1: that odd part would divide their difference 2, and two even powers of two (powers with even numerical value, not necessarily even exponent) differing by 2 are 2 and 4.

Moving to the next inverse exponent has an exact physical meaning on these sources:
\[
S(C,\epsilon)=(2C+\epsilon,-\epsilon),\quad
S^2(C,\epsilon)=(4C+\epsilon,\epsilon),\quad
S^3(C,\epsilon)=(8C+3\epsilon,-\epsilon),\quad
S^6(C,\epsilon)=(64C+21\epsilon,\epsilon).
\]
The landing stays exactly y. This is a move **between incoming edges**, not an iteration of either forward Collatz map. The +21 or -21 after a full turn is the accumulated carry (64-1)/3=63/3.

At precision C mod 3^k with sign retained, the map (C,epsilon)→3C+epsilon mod 3^(k+1) bijects onto the unit group; S becomes multiplication by 2. Its order is 2·3^k: the order modulo 3 is 2, and v3(4^t-1)=1+v3(t). At k=1 this is a literal hexagon: the three C mod 3 colors each occur twice, once per sign. Opposite vertices reverse the sign and negate C mod 3. Two opposite vertices (C=0 mod 3) are sterile as further odd landings. At all k, one complete turn at precision k changes the next ternary digit by a unit, since
\[
v_3\big(S^{2\cdot3^k}(C,\epsilon)_{\rm source}-C\big)
=v_3\left((2^{2\cdot3^k}-1)(3C+\epsilon)/3\right)=k.
\]
The sixfold Eisenstein action on this first register is also algebraically literal: the primitive sixth-root polynomial X^2-X+1 vanishes at 2 mod 3, but not mod 9. Mod 9, 2 has order six on the units anyway; the integral Eisenstein quotient substitutes r with modulus r^2-r+1, whereas this inverse chart derives its order from 3-adic lifting. The two hexagons need not share a lattice embedding or all higher modes.

Reading the first six inverse exponents gives
* y=1: 1−, 1+, 3−, 5+, 11−, 21+;
* y=7: 5−, 9+, 19−, 37+, 75−, 149+.

Here each sign is the chosen branch, not the sign of the integer. The second row gives 19 and 37 as consecutive inverse exponents on opposite rails above the same 7: 3·19−1=8·7 and 3·37+1=16·7. The first row gives 3 and 21 as exactly the sterile opposite phases of y=1. This is an arithmetic occurrence of 21, not a mechanism for its tournament exclusion.

## Lift the exact move to the five figurate terms

The inverse-exponent move works on the physical five-term tuples as soon as C>=3: the new center 2C+epsilon>=5 also permits both signs. The marked residual doubles **exactly**, but the full total has a carry:
\[
G_{-\epsilon}(2C+\epsilon)=2G_\epsilon(C)+5C(C+\epsilon)^2.
\]
Indeed f(2C+epsilon)-2f(C)=C(C+epsilon)^2. If the preferred full-count scale is the cubic factor 8 rather than the residual factor 2, the exact expression is
\[
G_{-\epsilon}(2C+\epsilon)-8G_\epsilon(C)=10\epsilon C^2-8C-6\epsilon.
\]
For C>=3 the plus side overshoots and the minus side undershoots. Their average error is -8C, and their difference 20C^2-12. This is an explicit example of a mark that is neutral for the normalized landing yet changes the absolute height, with the mismatch reduced to a signed quadratic when measured at the correct scale.

The parallel Chan–Pak task is to build a physical **change of source** with an equally explicit baseline correction, then cancel that correction with an independent move. The Collatz hexagon certifies only a shared odd landing in the arithmetic model. It does not supply such a tournament operation or show convergence.

Replay: node verify.cjs.
