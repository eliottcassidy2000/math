# Every pair of divisor-closed rational tangent gate sets can occur

In the [rational-shift denominator gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/89e7033278cf3740c598e4d13868b11621c1f9cb/sources/project03-rational-tangent-progression-denominator-gate.md), a reduced shift a/b permits arbitrarily long progressions on a prescribed side exactly when there are very good reduced approximants P/Q from that side with b|Q. Call an approximant very good along a sequence if Q²|α−P/Q|→0. For either side the possible denominators b therefore form a divisor-closed subset of the positive integers.

**Conversely, every ordered pair of divisor-closed subsets occurs, independently on the two sides.** One may take α Liouville if either subset is nonempty. This classifies the possible rational-shift gate profiles of the model, not the profile of the specific Lean rotation.

## Compile the congruence using only partial quotients 1 and 2

Use the consecutive convergent denominator state (q_j,q_(j−1)). Its update is T(a)=[[a,1],[1,0]]. Fix a modulus B≥3. The two matrices T(1),T(2) generate the upper and lower unit shears by T(2)T(1)^−1 and T(1)^−1T(2), respectively. Negative powers can be compiled into positive words because the matrices lie in a finite group modulo B. Their orders are even since their determinants are −1 and B≥3, so replacing inverses preserves the parity of the word length. Thus every elementary shear is a bounded-digit word of even length.

These shears can normalize any primitive denominator pair (u,v) to (1,0) modulo B. Pick c with w=u+cv a unit: for each prime divisor of B, primitivity either gives u a unit already or forbids just one c. Apply the upper shear by c, then the lower shear by −v/w to obtain (w,0). Unit diagonal scaling is also elementary: U(t)L(−1/t)U(t) is the matrix [[0,t],[−1/t,0]], and dividing on the right by the same matrix at t=1 gives diag(t,1/t). Take t=1/w. All these normalizing steps have even physical word length. To switch the index parity while retaining state (1,0), apply T(1),T(−1),T(0) in that order: the states are (1,1),(0,1),(1,0). Here T(a)=U(a−1)T(1), so each of those steps can be compiled into an odd-length word over 1 and 2. Finally T(d), compiled the same way, gives (d,1) at either desired index parity.

This is a concrete common-register construction: the *primitive pair* is the state, and there is no permission to set the two denominator residues or their signs independently without the shear witness. It parallels the [marked lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) and the signed divisibility gates in the [original tangent-window criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/89e7033278cf3740c598e4d13868b11621c1f9cb/sources/project03-rational-tangent-progression-denominator-gate.md).

## Stage construction and exclusion of spurious gates

Write α=[0;a_1,a_2,…]. At stage k use modulus B_k divisible by 6 and by 1,…,k. Schedule each wanted positive denominator d on each wanted side infinitely often, with d|B_k at its scheduled stages (enlarge B_k further if necessary). Starting from the current primitive pair, use the compiler to reach q_j≡d mod B_k, on the desired parity of j. The sign of α−p_j/q_j is (−1)^j, so that marks the side. Now choose the *next* partial quotient a_(j+1) greater than q_j^k+k. Every other partial quotient in the construction is 1 or 2. If neither set has a member, use any continued fraction with bounded partial quotients.

The continued-fraction error inequalities are

    1/(a_(j+1)+2) < q_j² |α−p_j/q_j| < 1/a_(j+1).

Thus the selected convergents are arbitrarily good, and all other convergents have normalized error at least 1/4. By [Legendre's criterion](https://www.numdam.org/article/JTNB_1994__6_1_81_0.pdf), any sequence of reduced fractions with normalized errors tending to zero eventually consists of convergents. Therefore it cannot introduce new gates through an off-schedule fraction.

For an allowed b, schedule d=b infinitely often on that side. It divides q_j, and the error tends to zero. For a forbidden b, once k≥b the test b|q_j is equivalent to b|d on every scheduled convergent on that side. Every d there is allowed, and its divisors are allowed. Hence forbidden b is excluded. With any scheduled side, the chosen large next partial quotients also prove the Liouville assertion.

For example one rotation can allow denominators dividing 6 or 5 on the positive side, and denominators dividing 10 on the negative side, with no others. Another can allow all odd denominators on one side and no even denominator on either side, despite being Liouville. The construction distinguishes the two sides, each numerator of the same rational denominator has the same fate, and no conclusion about irrational shifts or the actual Lean special case follows.
