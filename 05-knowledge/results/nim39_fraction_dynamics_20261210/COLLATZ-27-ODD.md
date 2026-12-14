# Six marked states at 27 and 61 factors over the two exit primes

**PROVED.** The six marked tournament addresses identify the six signed Collatz conjugacies at modulus 27 by a common cubic root 7 and a sign. The two exit primes 19 and 37 give the **same** number of conjugacies when adjoined separately to 27, but radically different numbers that are odd functions. With both primes there are $6^{61}$ conjugacies. The exponent counts independent factors of order six.

For odd $m\ge3$, use both labelled branches $H(x)=x/2$, $O_\pm(x)=(3x\pm1)/2$ on $\mathbb Z/m$. A signed conjugacy is a permutation $J$ with $JH=HJ$ and $JO_+=O_-J$. It is **odd** if $J(-x)=-J(x)$. Write $J=-C$ so that $C$ commutes with both plus-table maps. It is the permutations $C$ that form a group. A table has both arrows at each vertex. An integer trajectory additionally needs the parity guards.

## A common root selects the two rotations

Use the [six marked states and exit computation](GILBREATH-27-CLOCKS.md) with $e=3+6j$ and
$$
 B_j=(Y_e-2)/(9\cdot78557)=27^j.
$$
Modulo 19 this is $8^j$, so $B_j^2=7^j$ and $B_j^3=(-1)^j$. The first is the normalized input $64^j\bmod19$, and the second is negative exactly when $5\mid M_e$. In the [half-grid coordinates](HALF-PRIME-TRIANGLES.md) the chart bit is zero exactly for the negative sign.

The integer 7 is a primitive cubic root **both modulo 19 and modulo 9**, since $7^3-1=2\cdot9\cdot19$. Use the isomorphism of the two order-three subgroups sending the marked generator 7 to 7. Define on the table modulo 27
$$
 C_j(x)=
 \begin{cases}
 x,&3\nmid x,\\
 7^j x,&3\mid x,\ 9\nmid x,\\
 (-1)^j x,&9\mid x.
 \end{cases}
$$
Each rule is a permutation on its layer and commutes with halving. All outputs are unchanged modulo 9, and $O_+$ always lands in the fixed unit layer. So $J_j=-C_j$ is a signed conjugacy. The probes $C_j(3)/3\bmod9$ and $C_j(9)/9\bmod3$ read $j\bmod3$ and $j\bmod2$. This gives six different permutations, exhausting the [power-of-three classification](../../../research/signed_collatz_odd_table_conjugacy_rigidity_prime_power_three_20261214.md). No reduction of arbitrary residue representatives from 19 to 9 is being used.

Adding six to the exponent composes $C_j$ with $C_1$. The neutral swap adds 18 and composes with $C_3$, which changes just the deepest layer. These are the actual labelled moves on the [two arms](GILBREATH-27-CLOCKS.md#recovering-the-mark-from-actual-comparisons) when permitted. The tournament retains fewer edges than the full group action. Choosing the initial arm and initial phase is part of the identification.

## Exactly when all signed conjugacies are odd

**Theorem.** All signed conjugacies on the odd table modulo $m$ are odd functions if and only if
$$
 9\nmid m\quad\text{or}\quad -1\in\langle 2\rangle\pmod m.
$$
In particular, for $9\mid m$ it suffices and is necessary that the orders of 2 at all prime divisors have 2-adic valuation one.

**Proof.** For $9\nmid m$ use [mixed-table rigidity and fiber monodromy](../../../research/signed_collatz_mixed_odd_tables_fiber_monodromy_20261214.md). Whenever negation is a power of halving it commutes with every $C$. Conversely let $m=3^s b$, $s\ge2$, $3\nmid b$, and $b>1$. Look at the reduced point $(0,1)$ in the CRT coordinates modulo $3^{s-1}$ and $b$. Its halving cycle has length $L=\operatorname{ord}_b(2)$. The three lifts in the first coordinate are $0,\pm3^{s-1}$. On them the return $H^L$ is either the identity or a transposition. Both permit a nontrivial commuting permutation.

If the reduced negative point is in a different cycle, make a nontrivial choice only on the first cycle. It cannot commute with negation. If the negative point belongs to the same cycle, then $L$ is even and $2^{L/2}=-1\bmod b$. When $4\mid L$, the halfway shift fixes the three lifted first coordinates while negation swaps two. Any permutation is permitted by the full return. Choose one swapping zero with a nonzero first coordinate. Its propagation fails oddness. These are legal choices on the indicated cycle by the mixed-table theorem.

The remaining case is $L/2$ odd. Multiply $L/2$ by $3^{s-1}$, preserving the negative sign modulo $b$. This produces the negative sign also modulo $3^s$, since 2 has order $2\cdot3^{s-1}$ there. For $b=1$ the latter fact alone suffices. Equivalently one needs an odd power giving $-1$ simultaneously at all prime powers. Each individual order must be twice an odd number and then the least common multiple of the half-orders works. Lifting an order at an odd prime multiplies it only by an odd prime power. This proves the criterion.

**Counting rule for odd maps.** In the reduced cycle description, negation either pairs two different cycles or preserves a cycle. On a pair, choose on one side and transport by negation to the other. On a preserved nonzero cycle of length $L$, take the centralizer on the three lifts of **$-H^{L/2}$**. Its square is $H^L$, so this single test enforces both return consistency and oddness. At zero the two possible choices already commute with negation. Fixed unit fibers still have no choices.

## The exact product at every precision

For $m=27\cdot19^a37^c$, $a,c\ge0$, the two counts are
$$
 \boxed{\#J=6^{1+3a+3c+54ac}},\qquad
 \boxed{\#J_{\rm odd}=6^{1+3a+27ac}\,12^c}.
$$

| $m$ | all signed | odd signed |
|---:|---:|---:|
| 27 | 6 | 6 |
| 513 | 1,296 | 1,296 |
| 999 | 1,296 | 72 |
| 18,981 | $6^{61}$ | $12\cdot6^{31}$ |

Here 2 is primitive modulo 19 and 37. The half-powers are $-1$ and raising 2 to a third of each group order gives $2^6=7\bmod19$, $2^{12}=26\bmod37$. The full powers give $2^{18}=58\bmod19^2$, $2^{36}=38\bmod37^2$, so successive lifts of each order acquire the corresponding prime factor. At additive order $19^i$ the period of halving is $18\cdot19^{i-1}$, and at order $37^j$ it is $36\cdot37^{j-1}$ for positive $i,j$. Each single-prime stratum is one cycle. When both orders occur, the product splits into exactly **18 cycles**, the gcd of the two periods.

On the reduced 3-component modulo 9 we need only $0,3,6$. For the zero point of the other components the group is the original $C_2\times C_3$. Each nonzero cycle from the other components has length divisible by six. Coupling it with $0,3,6$ produces three reduced cycles, and the return on all their lifts is the identity since 3 and 6 lift to points of order nine. Each cycle therefore contributes a full $S_3$. This gives the first formula. In particular $61=1+3(1+1+18)$. The first factor is cyclic and the remaining sixty are nonabelian.

For a pure 19 stratum the halfway shift is odd and agrees with negation on the lifted 3-component, so all three groups survive. For a pure 37 stratum the halfway shift is even. Above 0 just a $C_2$ survives, and the cycles above 3 and 6 are paired, leaving a single $S_3$. This gives $12$ per stratum. For a mixed stratum no halving power negates both prime components, since the required exponents have opposite parities. Hence the 54 cycles form 27 pairs. This proves the second formula.

The number 61 here follows from the joint rotation periods, with no identification imposed on occurrences of 61 in other problems.

**FINITE-EXACT checks.** Run **python3 -B collatz_27_odd.py** for the [independent transport check](collatz_27_odd.py). It checks both branch equations on all six maps at 27, tests the criterion through every odd modulus up to 1,000 using the inherited fixed-fiber reduction, and counts by transport along doubling alone or doubling and negation on eight products through $27\cdot19\cdot37^2$. It uses no enumeration of permutations on the full large table.
