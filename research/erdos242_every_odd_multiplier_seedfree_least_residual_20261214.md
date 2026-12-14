# Every fixed odd multiplier admits a seed-free least-residual family under Dickson

The [5q](https://github.com/eliottcassidy2000/math/commit/502665e26d94e662507367c08d95e282619b3617), [7q](https://github.com/eliottcassidy2000/math/commit/c099030db329a042e2a936911a3bba6bad47f2a1) and [9q](https://github.com/eliottcassidy2000/math/commit/f998195eac84a8d824f55e948240dcca2ad07123) calculations suggest a uniform construction. No fresh-coordinate assumption is needed, however many lower rows reuse q.

**Theorem, conditional on Dickson.** Fix any positive odd integer R≥3. There are infinitely many primes q for which infinitely many primes p≡1 mod 840 have least positive successful residual exactly Rq. Each success is in the usual fixed-row Erdős–Straus criterion; this is not a proof of the unrestricted conjecture. The dependence of the progression and of the least residual on R and q is essential.

## 1. Select the marker and parameter prime forms

Fix an odd residue class e modulo 4 with Re≡3 mod 4. Put
```
J = { 1 ≤ j < R : j e ≡ 3 mod 4 }.
```
Every j in J is odd. Choose a prime t>R, also larger than 1+2|J|, such that
```
4t ≡ −1 mod lcm(R, all j in J).
```
Dirichlet applies to that invertible class. Prescribe q≡e mod 4 and q≡−R⁻¹ mod t. The two prospective fixed blocks for each j are
```
F_j(q) = (jq+1)/4,       F'_j(q) = (jq+4t+1)/4 .
```
Neither is divisible by t: both numerators are 1−j/R modulo t, and 0<j<R<t.

We can make all these blocks a **fixed integer times one varying prime**, simultaneously with q prime. Let K=1+2|J| and let E contain 2, all primes ≤K, and all prime divisors of the j’s; t is not in E. Choose a positive representative q₀ of the two prescribed congruences that is a unit at every prime in E. For each block take its actual E-supported part at q₀ as its fixed divisor f_j or f'_j. Shrink the q progression around q₀ by enough powers of E’s primes to preserve all those exact valuations. The new forms are q together with F_j/f_j and F'_j/f'_j. They are integral affine forms, unit at each prime in E and at t. At any remaining prime, the progression coefficient is a unit and the numerators have nonzero coefficients j, so at most K classes are excluded, fewer than the prime. The forms have distinct rational zeroes: −1/j and −(4t+1)/j cannot coincide across the two families when t>R, and neither equals zero. Dickson supplies infinitely many q. Every fixed divisor and corresponding rational ratio set is independent of q and is supported away from t.

The crucial signed calculation is
```
(−t/q) = −1.
```
If q≡3 mod 4 then R≡1 mod 4, and reciprocity reduces the symbol to −(R/t)=−(t/R)=−1. If q≡1 mod 4 then R≡3 mod 4, and it reduces to (−R/t)=(t/R)=−1. In both cases use q≡−R⁻¹ mod t and t≡−1/4 mod R. These are Jacobi symbols when R is composite.

## 2. One CRT progression for all lower rows

Fix a sufficiently large such q, with q>4t+1. The target residual is m=Rq. Below it, the rows that contain q in a or a+1 are exactly
- a=jq with j∈J;
- a=cq−1 with c a positive multiple of four and c<R.

There is also a distinct family a=jq+4t, j∈J, whose numerator will absorb q. Choose L to contain 840, R, m+1, each j and each c just named, each jq+1, each cq−1, and all a(a+1) for lower residuals other than the two displayed shared-coordinate families. Take the lcm of these entries, so q∤L. Put P=1+Ln. Fix n modulo q² with P≡−4t mod q, but remove the |J| residue classes that would give valuation at least two in P+jq+4t. They are distinct, since their pairwise differences are (j−j')q with 0<|j−j'|<q. One lift exists. Thus \(P\equiv-4t\pmod{Rq}\), and q is taken out **once** at each forced row.

## 3. Why no lower exit is open

We use the [two-exit criterion](https://github.com/eliottcassidy2000/math/commit/9d1faba6ab707169931cfb3619736803634d3efb) for X_a=(P+a)/4: its divisor quotients need to reach −1 or −P mod a. Jacobi symbols are multiplicative even for the composite lower residuals. For a≡3 mod 4, prime factors of (a+1)/4 are Jacobi-positive at a by reciprocity.

**Ordinary rows.** If a is in none of the three marked families, require \(T=(P+a)/(a+1)\) prime. The factors of X_a are Jacobi-positive, since the fixed block is (a+1)/4 and T≡P≡1 mod a. Both exits ask for −1 and fail.

**The rows a=jq.** Require \(T=(P+a)/(a+1)\) prime. We have P≡T≡−4t mod a: modulo j, both P and −4t equal 1; modulo q they equal −4t by construction. Thus T is Jacobi-negative at a, because (−4t/j)=1 and (−4t/q)=−1. Let S be the fixed block’s divisor quotient set; it is Jacobi-positive. In arithmetic representatives S is made of a fixed list of rational numbers supported away from t: the varying parameter prime in F_j is congruent to 1/(4f_j) mod a. The quotient set is \(S\{1,T,T^{-1}\}\). A hit on −1 would require 4t (or its inverse) in S, and the second target −P=4t is positive so again requires 4t in S. There is no rational equality by the t-valuation; for sufficiently large q there is no accidental congruence either, by clearing the finitely many fixed denominators.

**The rows a=jq+4t.** Require \(T=(P+a)/(q(a+1))\) prime; keep the fixed block F'_j and the removed factor q. Now P≡1 mod a, T≡q⁻¹ mod a, and reciprocity gives (q/a)=(−t/q)=−1. Hence the quotient set is S times q^h for −2≤h≤2. The antipode can only be hit at h=±1. This would require −q≡4t/j in S; gcd(j,a)=1 since j is odd and t>R. Again the nonzero t-valuation forbids equality in the rational register, and clearing denominators forbids accidental congruence for large q.

**The rows a=cq−1.** Require \(T=(P+a)/c\) prime, so X_a=(c/4)T. Its fixed coefficients are Jacobi-positive, since c/4 divides (a+1)/4 and T≡q mod a, with (q/a)=1 by reciprocity. Again P≡1 mod a and both exits fail.

For any testing prime other than q, choose n≡0 locally while keeping the prescribed q² phase. The cofactor values there are local units (of the forms 1, 1/q, or q), and so is P. At q a numerator root is possible only when a≡4t mod q; the only lower eligible rows at these phases are exactly jq+4t, where the q factor was removed and valuation fixed. The other special forms plainly take nonzero residues at q. Each form has a different rational root in P. Dickson applies to P and the finitely many cofactors.

At m, F=(Rq+1)/4 divides (P+m)/4, and t divides F. The actual divisor quotient t/F≡4t≡−P opens the second exit. Thus m is least.

## What makes this work

The marker t creates an exact nonzero valuation in each comparison target, but none in the fixed rational ratio lists. It lets one prove all the lower-row exclusions simultaneously for large q, rather than recalculating a new hand-picked small rational set for each multiplier. At the reused q-coordinate, all the marked valuations are repaired by one joint lift modulo q²; the other factor and Jacobi layers remain intact. This is a transfer of the integral-mark idea, not proof of the Dickson conjecture itself.
