# Collatz stopping, square classes, and uniqueness of the two fixed windings
2026-12-09. **PROVED:** each fixed winding separately has exactly one positive integer Pell parameter on the Gaussian rail, even if its width is allowed to be rational. **PROVED:** exact Collatz packet lengths on that rail and an effective candidate rule for all fixed rational slopes. **Not claimed:** uniqueness of the rational points of the genus-three joint inverse, uniqueness at a fixed length ratio, or general Collatz descent.

This closes the fixed marked-winding lane in the [positive block inverse](torus_winding_positive_blocks_20261209/README.md) and strengthens the [genus-three joint inverse](winding_jacobian_unit_distance_20261209/README.md) on the integer rail. The exact initial-odd-packet decoder comes from the [Collatz/Euler hierarchy](collatz_euler_packet_hierarchy_20261209/README.md); its distinction from genuine descent uses the [stopping-time shadows](collatz_refinement_floor_shadows_20261005.md). The concurrent [Collatz stopping laws at fixed length ratio](https://github.com/eliottcassidy2000/math/commit/4a0128203d8495ef978f5108711e88bb6026b17b) use different Pell rails and different input marks. They can have infinitely many positive blocks: fixing a ratio is not fixing a primitive norm-conic winding. The [concurrent Zsigmondy sieve](collatz_stopping_zsigmondy_cycle_sieve_20261209/README.md) transports multiplicative orders but not odd valuations, the precise extra datum needed here.

## 1. A literal stopping clock, not a conjectural descent on the curve

Put \(\epsilon=2+\sqrt3\), \(\epsilon^n=r_n+s_n\sqrt3\). These give all positive integral solutions to \(r^2-3s^2=1\). Use shortcut Collatz \(T(x)=x/2\) on evens, \(T(x)=(3x+1)/2\) on odds, and \(\tau(x)=\min\{j\ge1:T^j(x)<x\}\), possibly infinite. Mark \(x_n=r_n-2\) for \(n\ge2\). Because \(T(x)+1=3(x+1)/2\) on the odd branch, the initial odd run has length \(k=v_2(r_n-1)\). The Pell half-step gives
\[
r_{2m}-1=6s_m^2,\qquad s_{2m}=2r_m s_m.
\]
Here \(r_m\equiv2\bmod4\) and \(s_m\) is odd when \(m\) is odd; \(r_m\) is odd when \(m\) is even. Doubling once from an odd index adds two to \(v_2(s)\), and every subsequent doubling adds one. Hence
\[
\begin{array}{c|ccc}
 n & \text{odd }(n\ge3)&n\equiv2\pmod4&4\mid n\\ \hline
 k&0&1&2v_2(n)+1\\
 \tau(x_n)&1&2&\ge\lfloor k\log_2 3\rfloor+1\ (\ge8)
\end{array}
\]
The middle row of first-descent values uses \(x_n\equiv1\bmod4\), \(x_n>1\), so \(T^2(x_n)=(3x_n+1)/4<x_n\). For the last entry, the first \(k\) steps increase; after \(j\ge k\) steps one has \(T^j(x_n)\ge (3^k/2^j)x_n\), because every later step is at least a halving. No finiteness assertion is needed on that last branch.

## 2. Global certificate for a fixed winding

For a positive reduced rational \(C=A/B\), write
\[
L^2=r_n^2+Cr_ns_n,\qquad (BL)^2=r_n B(Br_n+As_n).
\]
If \(L\) is rational then \(BL\) is an integer, since its square is an integer. If \(p\mid r_n\) and \(p\nmid AB\), then \(p\nmid s_n\) by the norm equation, and \(p\nmid B(Br_n+As_n)\). Thus \(v_p(r_n)\) is even. The squarefree part \(\delta\) of \(r_n\) is supported on \(AB\).

For \(C=26/5\) and \(170/13\) the union of permitted primes is \(\{2,5,13,17\}\). Neither 5 nor 17 ever divides \(r_n\): \(\epsilon\) has order 3 modulo 5 and order 18 modulo 17, whereas for odd \(p\mid r_n\) we would need \(\epsilon^{2n}=-1\), requiring an order divisible by 4. These orders follow respectively from \(\epsilon^3\equiv1\bmod5\), and \(\epsilon^9\equiv-1\bmod17\) with \(\epsilon^3\not\equiv\pm1\bmod17\) (the only additional possible smaller order would divide 6). Modulo 13 the order is 12 and \(\epsilon^6=-1\); indeed \(\epsilon^3=26+15\sqrt3\) and its square is \(-1\) there, while \(\epsilon^2\not=-1\). Thus \(\delta\in\{1,2,13,26\}\).

The short Collatz branch \(\tau=2\) already rules out its entire class: even \(n\) give odd \(r_n\equiv1\) or \(7\bmod8\), whereas \(13u^2\equiv5\bmod8\) for odd \(u\). On this branch \(r_n\equiv7\bmod8\) by \(r_n-1=6s_{n/2}^2\), so \(r_n\) cannot be an odd square either. The remaining even branch would require a square \(r_n\). Cohn's theorem on \(X^4-dY^2=1\) permits \(X^2\) only at the first two Pell real parts, here 2 and 7, neither square; see [Cohn](https://doi.org/10.1093/qmath/26.1.279) and the statement in [Bennett–Walsh, Thm. 1.1](https://personal.math.ubc.ca/~bennett/BW-PAMS.pdf). For odd \(n\), \(v_2(r_n)=1\), so \(\delta=2\) or 26. [Bennett–Walsh, Thm. 1.2](https://personal.math.ubc.ca/~bennett/BW-PAMS.pdf) says that for squarefree \(\delta,d>1\), a real Pell part of the form \(\delta u^2\) can occur only at the first index divisible by \(\delta\). Here \(d=3\); the ranks for 2 and 26 are 1 and 3, with \(r_1=2,r_3=26\) already of those forms.

There is also an elementary reduction from the 26 channel to the 2 channel. Write \(n=3m\) since \(13\mid r_n\). The exact ternary factorization is \(r_{3m}=r_m(4r_m^2-3)\), with coprime factors because \(3\nmid r_m\). If 13 lies on \(r_m\), the cofactor would have to be an odd square; for \(r_m>1\) it is strictly between \((2r_m-1)^2\) and \((2r_m)^2\). Thus 13 lies on the cofactor, and \(r_m=2u^2\) forces \(m=1\) by the 2 channel. This illustrates how factor parity, not just a primitive prime, closes the ternary branch.

At \(n=1\) the two radicands are \(72/5,392/13\), neither a rational square. At \(n=3\) they give \(L_1=52,L_2=76\), with \(r=26,s=15\). The physical starts from the existing inverse are 12 and 60, giving the two pairs of blocks \(12..50\,|\,51..63\) and \(60..110\,|\,111..135\). The \(n=0\) width 1 has \(s=0\) and no positive two-block configuration. **Each winding is therefore unique on its own**, not merely on the intersection.

## 3. Exact general selector and what the local clock loses

For any fixed \(A/B\) on this rail enumerate the nonempty squarefree subsets \(\delta\) of the primes dividing \(AB\) which ever divide a real Pell part. For odd \(p\) compute the order \(t_p\) in the cyclic subgroup generated by \(\epsilon\) in \((\mathbb Z[\sqrt3]/p)^\times\). A rank exists precisely if \(4\mid t_p\) and \(\epsilon^{t_p/2}=-1\). Its zero indices are then precisely \(n\equiv t_p/4\bmod t_p/2\). For 2 the zero indices are odd. Write these as \(n\equiv\alpha_p\bmod 2\alpha_p\). Their intersection is nonempty iff all \(v_2(\alpha_p)\) agree, in which case the first common index is \(\operatorname{lcm}_{p\mid\delta}\alpha_p\): its ratios to the individual ranks are odd, and all common solutions are its odd multiples. By Bennett–Walsh, only that first common index can have squarefree part \(\delta\). Cohn removes the empty subset for \(n>0\). Evaluate the width exactly at this finite candidate list, then apply the physical divisibility and positivity checks in the winding inverse. In particular there are at most \(2^{\omega(AB)}-1\) positive candidates before merging repeated indices. This applies to the integral Pell rail, not to arbitrary rational \((r,s)\).

No test using only a fixed finite Collatz prefix and a fixed set of modular square-width checks can substitute for the global square-class theorem. At \(n=3\) the two natural starts \(r_n-2,r_n-1\) even have exact first-descent times 1 and 2. For any fixed congruence budget, take powers of \(\epsilon\) congruent to 1 modulo a multiple of \(130\) times that budget and the dyadic prefix modulus. Multiplying the seed by these powers preserves the square-width residues, the finite parity prefixes, and both exact short stopping times, at infinitely many larger indices. By the proof above those indices have neither actual square. The clock gives useful exclusion and diagnostic data, but the prime-by-prime parity restriction and the first-divisibility theorem are what finish uniqueness.
