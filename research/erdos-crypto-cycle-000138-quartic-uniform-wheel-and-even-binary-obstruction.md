# 000138 — uniform quartic wheels: binary obstruction and prime-conductor discriminant 73

Cycle 205/223. Independent arithmetic. The full uniform cubic wheel list (137) has the three exceptional wheels 15,24,30. At arity four, NOT ONE survives.

The unit d-multiset counts on residue s can only be supported on s≡d mod2 when n even. Say they are uniform if constant on all admissible residues (and all residues when n odd). For d=4 this holds iff n=1,2,p,2p with a prime p≥5.

Proof: at conductor4, if 4|n, P_4(z)=1+z². Writing m=φ(n)/2, the coefficient of z^(2k) in P_4^(-m) is (−1)^k binom(m+k−1,k), never zero. This rules out EVERY even arity for EVERY n divisible4. In particular v2(n)≤1 for a uniform quartic wheel.

At odd prime conductor p≥5 and d=4, m=φ(n)/(p−1), the coefficient is binom(m,4), because P_p^(-m)=(1−z)^m/(1−z^p)^m. Hence m≤3; this excludes squared p and any second prime ≥5. At conductor3 one gets binom(m,4)−m², m=φ(n)/2. Vanishing means m(m+1)(m²−7m−6)=0, impossible for positive integral m because the quadratic discriminant is 73. Thus no factor3. This proves necessity and the remaining single odd prime p≥5 has no nontrivial conductor beyond p (and 2p in the even case), with coefficient zero. Done.

Independent integer DP on every n≤300 gives 95 uniform cases, all exactly the list. Formula for p or2p uniform count is binom(p+2,4)/p=(p−1)(p+1)(p+2)/24.

## General arity controls
For prime p and n=p or2p, the whole uniformity decision is the simple condition d≠0,1 mod p: P_p^(-1)=(1−z)/(1−z^p). For powers of two: n=1,2 always uniform; n≥4 uniform iff d odd, since the high conductors all have h/rad(h) an even number, whereas conductor4 detects every even d. These are full equivalences, not sufficient finite checks.

A stronger warning for Andrica and prime-gap schemes: adding a fourth child to a cubic uniform count on the wheel30 does not preserve uniformity. The exact value for p3 has discriminant73, while the four-slot incidence description of 135 still has a free rank direction at s divisible3. The loss of cubic uniformity is not the loss of a specific prime-height witness.

Roots:
* [THM-2245 spectral quartic discriminant reduction](../01-canon/theorems/THM-2245-degree-fourteen-spectral-quartic-discriminant-reduction.md): parameter feasibility becomes an exact discriminant gate.
* [Hodge-Mumford binary conductor marked return](./hodge-mumford-binary-conductor-marked-return-and-symmetry.md): binary ramification needs multiple actual generators.
* [Square root divisor sign prime wheel tournaments](../05-knowledge/results/square_root_divisor_sign_prime_wheel_tournaments_20261209.md): two distinct square-root cuts on a common wheel.
* Kaczynski's marked binary trace-return separation gives the peer analogue: a first-rung count is not the full higher-precision return. Here conductor4 is a universal named witness.

No new consecutive-prime bound is asserted.
