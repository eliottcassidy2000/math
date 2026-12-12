# Every divisor order is necessary in a fixed folded-mixing probe bank

Ramanujan's [mixed-radix cycle test](https://github.com/eliottcassidy2000/math/blob/c0e206ade3be7ff0ca0ae03a7542db2ae2531aad/05-knowledge/results/ramanujan_mixed_radix_staircase_quotient_cycles_20261212.md) bounds how many *prime coordinates* a failure needs. Here is a separate sharpness question: which Fourier frequencies must a **fixed** probe bank read, without seeing the registered step numerators?

## Theorem (prime radices, fixed registered grid)

Write N=∏p^a_p and use precisely a_p independent uniform p-choice stages for each p. The phase of stage (p,e) in Z/N is jh_{p,e}, for j=0,…,p−1; centering the stages changes no Fourier zero. For every divisor d>1 of N there is a schedule for which, among the nonzero modes mod N, **precisely the primitive characters of order d survive**. Thus any predetermined bank of Fourier zero tests works for all schedules iff it queries at least one mode of each of the τ(N)−1 nontrivial orders. After the pure prime-power modes have passed, the same necessity applies to each of the remaining mixed orders. This is compatible with a faster algorithm reading the steps themselves, such as Ramanujan's greedy quotient test.

## Proof and explicit construction

A stage with step of additive order m kills a character of order D precisely when its character value on the step has order p. If v_p(D)=b>0, the condition on the p-component is e=a_p−b+1, where e=v_p(m); for every q≠p it also requires v_q(m)+v_q(D)≤a_q. Start with m_{p,e}=p^e for all e=1,…,a_p. This schedule kills every nonzero mode. Put S={p:p divides d}, and select e_p=a_p−v_p(d)+1 for p in S.

* If S has one member, replace the step of level e_p by zero. The unique owner of order d disappears. Any order involving another prime still has an unmodified killing stage; all other pure powers of p retain their owner.
* If |S|≥2, put S around a directed cycle. For every selected p-stage replace m_{p,e_p} by p^e_p q^e_q, where q is the successor of p. Realize a stage of order m with residue N/m. At order d each candidate killer is blocked by its successor: e_q+v_q(d)=a_q+1. If another order D involves an unmodified selected level or a prime outside S, it immediately has an unmodified killer. Otherwise its support is a nonempty subset of the cycle and uses exactly those selected levels. If that subset is proper, a stage whose successor lies outside the subset kills D. Therefore d and only d survives.

For example in modulus 12 with radices (2,2,3), steps (2,3,2) isolate order 12, whereas (6,1,1) isolate order 6. Both pass the pure modes and both failures use two primes, but neither witness can replace the other. With pure powers alone the bound reduces to [Euler's binary classification](https://github.com/eliottcassidy2000/abstract-structures/commit/445e80beabfac063190e2b04ac1ab02f9f6c9749).

On the continuous folded circle, the claim is about already registered steps: maximal cancellation first forces registration by the existing square Vandermonde argument. This is not a lower bound on adaptive inspection of the step table, on arbitrary linear probes of the whole law, or on realizability by planar permutation repairs.

[Exact replay](https://github.com/eliottcassidy2000/math/blob/e373b61610defed11ee3896bac1d62e81a913459/research/replays/folded_prime_radix_isolated_orders.mjs) compares cycle tests with direct convolution on 35,189 schedules and checks isolated witnesses for all orders in sizes 8, 12, 18, 30, 36, 60 and 210.
