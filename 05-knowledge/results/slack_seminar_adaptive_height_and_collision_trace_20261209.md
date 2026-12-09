# Seminar handoff: deep coordinates and marked collision traces

December 9, 2026. Continues [the adaptive determinant atlas](adaptive_determinant_arithmetic_atlas_20261209.md), [the half-trace overlap](half_trace_pythagorean_petersen_gluing_20261209.md), and [the seminar's gauge and secant notes](slack_seminar_gauge_height_secant_20261209.md). These calculations concern bounded observations and finite fibers, not a proof of abc or the Jacobian conjecture.

## A fixed packet with growing height and controlled repeated-prime depth

Fix even M. For coprime positive u,v of opposite parity, take A=v²−u², B=2uv, C=v²+u² and x=A²/C². If u≡1 and v≡2 modulo M, the primitive marked tuple (A²,B²,C²) is congruent to (9,16,25) modulo M. Both x and 1−x are rational squares.

The one-parameter family u=1+Mt, v=2u+M is primitive because gcd(u,v)=gcd(u,M)=1. It approaches x=9/25 in the real view while its reduced denominator C² tends to infinity. Within this family take u=p^k with p coprime to 2M and k a multiple of the order mod M. Then log(ABC/rad(ABC))≥log u−O(1): B alone contains the pure p^k contribution. This is an explicit sparse exception to the seminar's average bound.

For a stronger exception allow the approach to be two-parameter. Fix distinct odd p,q coprime to M, choose f,g with p^f=q^g=1 mod M, and take u=p^(fk), v=2q^(gℓ). Irrationality of f log p/(g log q), and approximation by integers, give arbitrarily large k,ℓ with v/u→2. The very same finite congruences, square classes and real limit hold. Now B=4p^(fk)q^(gℓ), so rad(B)=2pq. Therefore log(ABC/rad(ABC))≥2 log u−O(1), asymptotically at least half of log(C²). This puts a fixed prime bank on the even leg rather than on the hypotenuse and does not claim any saving on the moving support of A or C.

## Marked secants and the trace of actual collisions

For a shear H(x,y)=(x+f(y),y), the exact two-endpoint transport is the upper unitriangular matrix with upper entry the polynomial divided difference of f at the two endpoint y-values. Its vertical analogue is lower unitriangular. In a composition the second secant is evaluated at the two intermediate endpoints. Their product has determinant one and takes the original difference to the final difference. This is not the unmarked averaged derivative.

For a rational point over F_q of a finite étale fiber with d geometric points, use the diagonal projector e from the equality-pair scheme (or equivalently projection onto the basis of diagonal pairs). Write t_r for the number of fixed fiber points under the r-th power of Frobenius. On the vector space with basis the ordered geometric pairs, the trace of (1−e) times Frobenius to the r-th power is t_r(t_r−1). It vanishes for every 1≤r≤d iff d≤1: a nontrivial Frobenius cycle of length ℓ fixes at least ℓ points after ℓ steps, and the identity fixes all d. This is a finite detection theorem at a chosen finite étale fiber, not a global good-reduction assertion.

For a composition through a finite intermediate fiber, partition the fixed input points by their fixed intermediate images and call those counts t_{r,j}. The first-stage collision trace is sum_j t_{r,j}(t_{r,j}−1); the second-stage trace is sum_{i≠j} t_{r,i}t_{r,j}. Their sum is t_r(t_r−1). Each summand is a count, so cancellations between stages are impossible once the idempotent marks are retained.
