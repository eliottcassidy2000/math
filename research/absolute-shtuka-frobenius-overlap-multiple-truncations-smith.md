# Frobenius overlap at every multiple of the nilpotence cutoff

The [complete Frobenius overlap spectrum](https://github.com/eliottcassidy2000/math/blob/533855ace1120d8fb11e6eecb3501190eb5c6137/research/absolute-shtuka-frobenius-overlap-complete-smith-cyclotomic-gluing.md) extends from X^q to **X^(m q)** for every integer m≥1, with q=p^a. Raw cyclotomic branches still miss one charge per retained seam, but they now split into two adjacent Smith heights at each branch.

There is one free direction. For each i=1,…,a put e_i=(p−1)p^(i−1), s_i=p^(i−1)−1, and divide N=mq−1 by e_i as N=e_i t_i+r_i with 0≤r_i<e_i. Put u_i=r_i−s_i. The Smith exponents contributed by this branch are

    t_i + (a−i)       with multiplicity e_i−u_i,
    t_i + (a−i) + 1   with multiplicity u_i.

Since N is one less than a multiple of p^(i−1), the remainder r_i is also one less than a positive multiple of p^(i−1). Thus u_i≥0 at every branch. At m=1 all u_i=0, recovering the old spectrum. For p=3,q=9,m=2 this gives three 2s, three 3s, one 9, one 10, and the free direction.

## One generalized seam

Use the same notation and integral fiber product B_i=O_i ×_(k[X]/X^s) B_(i−1), with O_i a DVR with uniformizer x and x^e=pU. Put L=B_(i−1) and M=multiplication by X^N on L. As in the previous proof, lift representatives using J and write B_i additively as (x^s u+Jv,v). Then the first coordinate of multiplication by X^N in the (u,v) chart is

    x^N u + x^(N−s) Jv − x^(−s) J(Mv).

For i≥2, M is divisible by p^(t+2). Indeed at N₀=e+s=p^i−1 the old theorem on the lower lattice gives at least p^(p+1) in every slot (equivalently, the first step of the old induction). We have N=N₀+e(t−1)+(r−s). Multiplication by X^e is divisible by p on L, since the reduced lower polynomial is X^s with s≤e. This contributes at least t−1 extra powers; p+t≥t+2. The last nonnegative power X^(r−s) is integral.

Factor p^t U^t x^(r−s) from the top output. The resulting top row is [x^s,T] where

    T = J − p^(−t) U^(−t) x^(−r) JM.

The correction is in pO_i since M is divisible by p^(t+2) and r<e. So [x^s,T] is onto O_i, and its kernel projects exactly to pL, just as in the old proof. Split the domain along this surjection. The first output on the split part is multiplication by p^t U^t x^(r−s) on O_i; its Smith exponents are t and t+1 with multiplicities e−(r−s) and r−s by the uniformizer filtration of the degree-e Eisenstein ring.

The lower output on the chosen section can be cleared even though the top block is not scalar: M is divisible by p^(t+2), and the inverse of the top block carries O_i into p^(−t−1)O_i because 0≤r−s<e. Hence the clearing homomorphism is integral. The remaining lower restriction is M on pL, giving pM. This proves the seam law. At i=1 there is no lower lattice and multiplication by X^N on O_1 gives the two heights directly with s_1=0. Iterating proves the formula.

The free direction and X^N conversion are unchanged from the earlier augmentation-ideal argument. This generalization varies the truncation, not the underlying field or the global comparison axiom.
