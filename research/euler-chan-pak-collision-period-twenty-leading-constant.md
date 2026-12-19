# The optimal Chan–Pak collision error has a twenty-band leading coefficient

Use the [exact carry classification](https://github.com/eliottcassidy2000/math/blob/905252b55db9e51ee2074bc57ba9b3b6762ed4f1/research/chan-pak-sevenfold-exact-convergence-exponent.md) and the [base-four height bands](https://github.com/eliottcassidy2000/math/blob/c9fb47edaa301da19550379831d3b4bb6772b49a/research/chan-pak-sevenfold-collision-base-four-height-lock.md). Let E_m be the minimum of Q−Q*, where Q=d²/v, Q*=81/124, over collisions in the m-th band within a fixed sufficiently small relative width of (496/9)4^m. Then
```
E_m = Q* · 2^(-(m+1)/10) [ C_m + o(1) ],
C_m = min_{J odd integer} [ 2^(-z) + (9/62)·2^(9z) ],
z = J−(m+1)/10.
```
The coefficient C_m is periodic in m with period 20. It is not constant. The two assignments of the distinguished bits have the same leading coefficient.

## Only the first carry branch can compete

An optimum is near-sharp by the known all-band construction, and its error is O(2^(-m/10)). The three-term lower bound from the carry classification forces J,s≥m/10−O(1). With h+1=kJ, m=h+s, this rules out k≥27 for all sufficiently large m. Hence k=9, J is odd, and s=m+1−9J. Both J and s must be within a bounded additive distance of (m+1)/10. Conversely every odd J in such a bounded window gives a real collision, for either middle suffix assignment, by the exact prefix formula. The corresponding height is in the required band for large m by the height lock (alternatively by the explicit height formula).

## First-order budget with no unknown carry coefficient

Set X=2^J, r=2^s. The common prefix cancels from the reversal gap; for the exact suffixes, D=3(X^9+1), δ=3(X+1), and the reversed integer gap in width 2+J+h+1 is δ. Thus the numerator in the signed count identity is exactly
```
d(R(v+d)−R(v)) = (9/4)(1+1/X)(1+1/X^9).
```
The stripped larger address is odd. For either middle suffix assignment its first additional set bit is at position h+1 or higher; thus R(v+d) = r^(-1)(1/2+O(2^(-h))). The error in the signed count identity is O(m 2^(-m)), uniformly for the bounded competing offsets. Expanding the quotient now gives
```
Q−Q* = Q* [ X^(-1) + (9/62)r^(-1) ] + o(2^(-m/10)).
```
Factor out 2^(-(m+1)/10) and substitute the relation for s to obtain the formula. The minimizer of the displayed function on the odd lattice lies in a bounded window uniformly over the phase, so minimizing and taking the uniform error commute. Adding 20 to m translates the odd J lattice by two. For instance m≡9 gives C_m=1+9/62, while m≡10 gives C_m=2^0.1+(9/62)2^(-0.9); the adjacent odd choices are worse in both cases. This is the leading coefficient for the collision problem in this one profile, not a Chan–Pak counting density.
