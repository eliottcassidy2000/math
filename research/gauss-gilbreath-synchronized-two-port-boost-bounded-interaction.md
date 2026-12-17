# Synchronized optional prime boosts with bounded interaction

Combine [Cauchy's prime collision packet](https://github.com/eliottcassidy2000/math/blob/0745aa2a872758f534d4da12be9681e4ae4c4a7a/research/gilbreath-optional-bridge-unbounded-singular-series-boost.md) with the [actual bridge two-port interaction](https://github.com/eliottcassidy2000/math/blob/a93cda0906e54273e1b49f1ebcbe346fa9bf2497/research/gauss-gilbreath-168-two-port-bridge-wheel-anti-correlation.md). In one admissible dyadic family both add-one-site singular-series ratios are unbounded *on the same subsequence*, but the joint ratio divided by their product always belongs to [3/4,1].

For q=2^s≥16, before scaling the half-gap tape is
`(1,2,q+6,6,8) | 11 | (1,2,6,q+6,8)`.
Its marked left edges are (1,1,q+3,q−1,5) and (1,1,3,q−7,1); first positive drops are at 3 and 4. Direct folding gives the same ordered valuations on both sides: (0,1,1,1,3);(0,2,s,1);(0,2,1);(0,1);(0). The top rows agree mod q. Mandatory half-offsets are
`B={0,1,3,q+9,q+15,q+23,q+34,q+35,q+37,q+43,2q+49,2q+57}`.
Use the optional half-offsets x=q+32 and y=q+33. Convert to physical offsets by multiplying by 2·15015, where 15015=3·5·7·11·13. Odd scaling of the half-gaps preserves the valuation and drop checks. All fourteen marks are admissible: they coincide through prime 13, and every larger prime has more than fourteen phases.

Write R(S) for the normalized singular-series quotient when adding the set S of ports to the mandatory bank. At p≤13 both ports are inactive (their residue is already used by a mandatory site); for p≥17 port residues are distinct. The factor in R({x,y})/(R({x})R({y})) equals 1 unless both are active, when it is `1−1/(a_p−1)^2`, where a_p=p−ν_p(B)≥p−12. Thus the product is at most 1 and at least the product of `1−1/n²` over all integers n≥4, which telescopes to 3/4.

Use Cauchy's positive-density class above 13 in which ord_p(2)=8b_p with b_p odd. For any finite subset, choose an odd L divisible by every b_p and set s=5+4L. Then 2^(s−5)≡−1 at every selected prime, so q+32≡0. Both ports collide with mandatory sites: x with 0 and y with 1. Both add-one ratios gain (1−1/p)^−1 at each selected prime. For the other primes ≥17 either add-one local factor is at least `1−12/((p−1)(p−12))`, whose product is positive. The selected primes have divergent reciprocal sum, so one sequence of growing packets drives both marginal ratios to infinity. The 3/4 bound then drives the joint ratio to infinity along the same sequence.

For any bounded-size mandatory bank with two ports of fixed nonzero difference, only finitely many primes can identify the ports with each other. Beyond them the interaction has a uniformly summable p^−2 tail. For this dyadic family each finite head is periodic in s, giving a continuous extension of the interaction to the profinite exponent closure with uniform O(1/P) tail error beyond P. The two unbounded marginal products do not enjoy such uniform convergence. As in the [affine-mark palette work](https://github.com/eliottcassidy2000/math/blob/10a2b3ff11b32ae10772595d90fd25c580abbcad/research/littlewood-affine-tangent-gates-exact-profinite-profiles.md), it is the joint compatible phases, not separate low-order reports, that identify what survives finite projection.

No claim of actual prime occurrence or of a leading-wall bound.
