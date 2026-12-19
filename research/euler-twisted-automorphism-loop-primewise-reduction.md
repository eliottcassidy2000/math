# Split automorphism loops have independent primewise twisted kernels

The [single-split-phase result](https://github.com/eliottcassidy2000/math/blob/a88ce1f01a4aa883b2437f3b14eb52579bb185f8/research/automorphism-loop-one-split-phase-twisted-kernel.md) gives the recurrence
```
K' = Hom(L_ab,Z(K)) ⋊ Aut(K)
```
for the eventually killed nilpotent kernel of a finite abstract loop. In such a periodic sequence the prime support of K is constant, and every Sylow factor has its own **independent** recurrence
```
K_p' = Hom((L_ab)_p,Z(K_p)) ⋊ Aut(K_p).
```
Every odd-prime factor is nonabelian at every phase. Thus sharing primes with the complete factor introduces shears, but does not enable transfer of information between different kernel primes. The minimal period of the kernel loop is the least common multiple of the periods of its occurring Sylow sequences.

## Proof

Write K as the direct product of its characteristic Sylow subgroups P_p. Then Aut(K) is their automorphism group product, and the Hom factor likewise splits as a product with targets Z(P_p). The action respects precisely these components. Let T_p denote the resulting factor Hom((L_ab)_p,Z(P_p))⋊Aut(P_p). Because the whole next kernel is nilpotent, each T_p is nilpotent and each quotient Aut(P_p) is nilpotent.

Use the [primewise local theorem](https://github.com/eliottcassidy2000/math/blob/132e0d623cc95874aa2dd68f51a6858eecfd76f0/research/weil-automorphism-tower-nilpotent-loops-split-primewise.md): if P_p is nonabelian its automorphism group is a p-group here; if p is odd and P_p is abelian it must be cyclic; if p=2 every permitted abelian P_p also has a 2-group of automorphisms. Thus the only possible off-prime contribution is a smaller prime in p−1, from a cyclic odd P_p.

There is an extra constraint absent from an untwisted argument: if P_p is nontrivial cyclic for odd p, then (L_ab)_p must be trivial. Indeed otherwise the Hom factor is a nontrivial p-group, and inversion on P_p induces an involution of T_p acting on this factor by negation. Since p is odd, the action is nontrivial, contradicting nilpotence, which requires different Sylow factors to commute. Therefore each cyclic odd factor in this situation has precisely the untwisted outgoing map, whose own p-part is cyclic of strictly smaller order, or disappears.

Take the largest odd kernel prime occurring anywhere in the finite sequence. If a factor at that prime disappears, no smaller prime can restore it, and a phase with no such factor contributes nothing there from Hom. If it becomes cyclic, the previous paragraph forces repeated shrinkage to disappearance, since nothing else supplies this prime. Both contradict periodicity. Thus this largest prime stays nonabelian and sends no off-prime contribution. Descend through the odd primes in turn. Finally the 2-factor cannot exchange with any other factor. This establishes independent Sylow recurrences and constant support; periodicity and uniqueness of the characteristic Sylow decomposition give the period statement.

In particular any genuinely nonconstant split loop gives a nonconstant prime-power twisted kernel loop by selecting a nonconstant Sylow sequence. This is a reduction, not a construction of any such loop or a reduction from Collatz.
