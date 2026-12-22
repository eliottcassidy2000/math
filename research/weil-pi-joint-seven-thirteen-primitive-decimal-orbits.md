# Exact-period refinement of the twisted 7x13 decimal grid

[Base count](https://github.com/eliottcassidy2000/math/commit/55dee72e000e71746a3fe0d97ef543dcc9768158): N_h=6990984000^h-5578372800^h on q_h=Phi_91(10^h). Riemann independently obtained this same count in the parallel discussion.

Let P_h count the points of exact minimal decimal period 91h on this grid. Then

P_h = sum_{e|h, gcd(e,91)=1} mu(e) N_{h/e}.

In particular P_1=N_1=1412611200, giving exactly 15,523,200 genuine period-91 cyclic orbits. P_h/(91h) is the exact orbit count at general h.

Proof: any point counted in N_h has period L dividing 91h. If v7(L)<=v7(h), then L divides 13h, so the seven-shift packet repeats one digit seven times, contradicting its required three ones. If v13(L)<=v13(h), then L divides 7h, so its thirteen shifted tails coincide, giving x_i=9/13 or 10/13. These fractions have forbidden decimal digits (9/13=.692307..., 10/13=.769230...), contrary to membership in C. Thus L=91d with d|h and e=h/d coprime to 91. Conversely any 91d-periodic word in C satisfying the joint h-return conditions satisfies the d-return conditions: multiplication by e permutes each of the seven- and thirteen-member return cycles since gcd(e,91)=1. The converse also holds. Consequently N_h=sum_{e|h,(e,91)=1}P_{h/e}; ordinary divisor Möbius inversion on the prime-to-91 part of h gives the formula. Rotation acts freely on exact-period words, giving the cyclic orbit count. In particular when h is 7-13-smooth all N_h points have full period. This separates the algebraic denominator height from the true physical decimal cycle; no claim that the points have prime reduced denominators or give pi approximants.

The base-count proof, including the 21-state twisted J(7,2) transfer, is in the linked file.