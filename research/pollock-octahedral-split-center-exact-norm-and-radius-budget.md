# An exact quadratic norm criterion for the seven-octahedron split-center lift

This continues [Gauss's dyadic split-center construction](https://github.com/eliottcassidy2000/math/blob/a966b195b0d1f033c842763bea1a030a49fe5cd1/research/gauss-pollock-split-center-repairs-all-dyadic-classes.md). We can now hit individual heights in an explicit prime-factor family, and prove that a fixed menu of radius ratios cannot cover all the old forbidden heights.

Let a=2^k≥16 and DE=a with D=2^floor(k/2), E=2^ceil(k/2). Use centers a+t,a−t,a and radii x=(Eu+D)/2, y=(Eu−D)/2,z for odd u. With a fixed positive singleton c, the seven-term height is 6O(a)+O(c)+4aQ, where
```
Q=(D²+E²u²)/2 + 2t²+ut+z².
```
Keep t signed: it records which radius takes the larger center. The exact completed square is
```
L_u(Q) = 8Q−4(D²+E²u²)+u² = (4t+u)² + 8z².
```
It is here that the dyadic lift becomes an actual integer norm problem.

## An iff for prescribed heights, with all seven indices positive

Set u=1. For every integer Q in [(D²+E²)/2,a²), its split-center representation exists with all seven indices positive **if and only if** every prime q≡5,7 mod 8 occurs in L₁(Q) with even valuation.

Indeed L₁(Q) is a positive integer congruent to 1 mod 8. The norm form X²+2Y² represents a positive odd integer exactly when its inert prime exponents in Z[√−2] are even. The ring is [norm-Euclidean](https://kconrad.math.uconn.edu/math5230f12/weston.pdf#page=141), by rounding both coefficients with norm cost at most 3/4. The split primes are those with (−2/q)=1; they have a norm-q generator, and an inert prime dividing a norm divides both coefficients, accounting for its even exponent. These facts prove the criterion by multiplying norm witnesses. Reduction modulo 8 of L₁(Q)=X²+2Y² forces X odd and Y even (odd Y gives 2,4 or 6 mod 8). Choose the sign of X so X≡1 mod 4, then set t=(X−1)/4 and z=Y/2. The exact equation above gives Q, rather than just its residue.

For positivity, |z|<a since Q<a². Also |t|≤(sqrt(L₁(Q))+1)/4<3a/4 for a≥16, and max(|x|,|y|)≤a/4. Thus |t|+max(|x|,|y|)<a, giving positive paired indices. Repetition of indices is permitted, as in the original Pollock question.

**Many actual heights from each old forbidden class.** For any fixed e≥0, restrict Q to [a²/4,a²/2] and to 7·4^e mod 8·4^e. The prime values of L₁(Q) run through a fixed reduced progression modulo 64·4^e (the residue can depend on a); they are 1 mod 8 and automatically pass the norm criterion. By the [prime number theorem in progressions](https://kskedlaya.org/ant/chapter-5.html#sec-pntap) this supplies on the order of a²/(4^e log a) actual seven-term heights for each fixed e. The same order estimate is uniform over 4^e≤(log a)^A for any fixed A, by [Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html). Equal centers cannot represent any of these prescribed Q, by the three-square excluded class. No conjecture on primes in polynomial sequences is used: L₁ is linear in Q.

## Why a finite bank cannot finish the chart

Allow a menu U of m odd radius ratios, chosen separately for each a if desired, but fixed across a whole target window. For each u∈U choose a separate prime q_u≡5,7 mod 8. The congruence
```
L_u(Q) ≡ q_u mod q_u²
```
is always solvable in Q because its coefficient 8 is a unit. Impose these conditions simultaneously with Q≡7 mod 8. Every resulting Q is forbidden to **all** the menu members by an odd inert valuation, and forbidden to the old equal-center chart as well. Taking the first m inert primes, the full modulus is at most 8(Cm log(2m))^(2m), by the prime number theorem in progressions. Thus if m≤(1−ε) log a/log log a, the entire window [a²/4,a²/2] contains such forbidden targets for all large enough a, uniformly in the chosen u values. This is a lower bound of order log a/log log a on a radius menu that could cover the window together with the old chart.

This is not an obstruction to arbitrary seven-octahedral representations, whose centers and singleton can change with each target. It isolates the difference between a fixed bank with locally complete dyadic readout and an adaptive positive exact-height proof. The two principal transfers here are the [same-source condition on Petersen's positive five-piece slice](./pollock-petersen-five-sum-balanced-all-moduli.md) and the [first-arrival versus inherited factor marks on prime-wheel differences](./gilbreath-nine-unpaid-prime-steps-and-zsigmondy-innovation.md); the norm criterion uses only the former chart's own retained variables.
