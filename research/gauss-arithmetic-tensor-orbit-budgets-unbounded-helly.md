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

## The same unbounded obstruction for doubling on a cyclic group

The shorter inversion proof is not essential. Hold a fixed set of fully good comparison orbits as background and take the cyclic CRT group C_p × C_q, with q=2^K−1 and K chosen large so that ord_p(2) does not divide K. Then p and q are coprime. The doubling permutation on C_q has at least (q−1)/K nonzero orbits; take K large enough to choose a distinct nonzero auxiliary orbit for every active cap above. For the orbit labelled by each k, lift its one good character to (k,b_k), with b_k taken from its own auxiliary orbit. These lifted characters lie on distinct doubling orbits. There is only one good label per active orbit, so its exact budget remains the cost of that single Fourier factor.

Make the pure C_q characters fully good. The exact orbit-allocation rule forces unit-modulus coefficients there, and thus the two atoms have the same C_q coordinate. Their split difference is (d,0) with d≠0, so every active orbit reads precisely the former frequency k·d mod p. The H+1 caps therefore still form a minimally infeasible family given that fixed background. Allowing background constraints to count in the family cannot lower the Helly obstruction: dropping any one active cap makes the entire family feasible even with all the background imposed. In particular no dimension-free arity of consistency checks suffices for doubling either. This uses CRT marks to separate orbits without changing the quotient on which they are evaluated, in the same spirit as [the Fano lift at 21](https://github.com/eliottcassidy2000/abstract-structures/blob/35f09827d177775cc8ae46649ab0062f288accf5/abstract-concepts/fano-fourier-cyclic-lifts-minimum-21.md).
