# Exact orbit-budget feasibility has unbounded Helly number

The [three-doubling-orbit obstruction](gauss-arithmetic-tensor-three-orbit-budget-obstruction.md) uses identical caps and long orbits. If one allows inversion as the comparison permutation, there is no absolute bound on the number of orbits required to witness infeasibility, even at mass two on a cyclic prime group.

Fix a prime p≥5 and write D=(p−1)/2. Take G=C_p and comparison permutation k↦−k. Mark one good character in each orbit used below, so its exact cost on a split δ_0+δ_d is

    W(rho(kd)),   W(t)=−log cos(πt/p),

where rho is least absolute residue and 1≤d≤D. Here W is strictly increasing (in contrast with the omitted-factor expression on a whole doubling orbit). Thus giving the orbit a cap W(b) means rho(kd)≤b.

For any 1≤H<D, make the following H+1 separate budgets:
- orbit of 1, with cap W(H);
- for every j=1,…,H, orbit of the character k_j=D/j mod p, with cap W(D−1).

All H+1 orbits are distinct: k_i≡±k_j implies i≡±j, impossible for distinct i,j in this range, and k_j≡±1 would give j=D in the reflected interval. The first cap leaves exactly the distances 1,…,H. For each j, exactly one split distance fails the k_j cap, namely j: rho(k_j d)=D iff d≡±j. Hence the family is infeasible. Deleting k_j's cap restores j; deleting the orbit-1 cap restores D. Every proper subfamily is therefore feasible. For H=D−1 this gives a minimally infeasible family of size D, the total number of nontrivial inversion orbits, so it is sharp on each such p.

On a 31-clock one can use fifteen distinct budgets with full infeasibility but every fourteen jointly feasible. Only two exact cap values are required, and the construction works for arbitrarily large primes. This is a formal split-defect language result; the zero-distance point mass is deliberately outside the question, and no connection to actual prime gaps is asserted.
