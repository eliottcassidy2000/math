# Short-period radix factors can be deleted from the actual twin pool

The [Mersenne fixed-histogram obstruction](https://github.com/eliottcassidy2000/math/blob/82007a8087fb8340b858afec9a8e23ac02395ae1/research/littlewood-hardy-littlewood-fixed-histogram-mersenne-mixing-barrier.md) has large relative error at some individual residue classes. The [exact missing residue](https://github.com/eliottcassidy2000/abstract-structures/blob/290920d6a17c483d9b9136aedc2b5b0e6c239bff/abstract-concepts/fixed-digit-histogram-mersenne-complement-obstruction-twin-carries.md) makes this failure literal even with the real carry suffix fixed. We can nonetheless remove all short-order **prime factors when used as mark radices** from the positive valuation pool that the triangle-deficit route actually needs. No mixing or cancellation estimate is required for this deletion.

Fix an integer base b≥2. Call a prime p exceptional if p divides b or ord_p(b)≤D, where D≥1. For actual twin starts n≤X, let P_D(X) be the portion of the one-start pool weighing pairs p^a|n+1, q^j|n+3 by log p log q, p,q≥5 distinct, in which either p or q is exceptional. One may include all such powers or just the middle-radix ones. Uniformly for 1≤D≤X^(1/8), with L=log X,

    P_D(X)/L² ≪_b X (1+log(D+1)+log log X)/L³.

Thus for D=X^o(1) the deleted mass is o(X/L²), regardless of whether the twin asymptotic holds. In particular deleting the factors of every b^ell−1 for ell ≤ (log X)^A, plus the primes of b, preserves the main-term equivalence of the [original two-mark test](https://github.com/eliottcassidy2000/math/blob/9815c96a91daa71ac4554855c4a6ea7b62739114/research/hardy-littlewood-two-mark-off-diagonal-carry-test.md). Unlike the [small-product cutoff](https://github.com/eliottcassidy2000/math/blob/c9873eae392b0a9529e54487fe33eda1bf4661a1/research/hardy-littlewood-two-mark-small-crt-mass-bound.md), this removes a bad factor even if the other mark's power is large.

## Proof

A prime with order exactly d divides b^d−1. In particular the product of all exceptional primes divides b times the product of b^d−1, d≤D. The sum of their logarithms is O_b((D+1)^2). For Y≥2, the sum over all exceptional powers >Y of (log p)/p^a is O_b((D+1)^2/Y): for each prime the tail is bounded by twice its first term.

Bound the other mark's weight by log(X+3) at each n, using the exact identity Σ_(p^a|m) log p=log m. For a power >Y, n+1 or n+3 is a positive multiple of that power, so the number of candidate n≤X is at most (X+3)/p^a. This gives a contribution O_b(X(D+1)^2/(Y L)) after normalization, without a sieve and with no restriction on the product of powers.

For p^a≤Y≤X^(1/2), the one congruence n≡−1 or −3 mod p^a gives the two twin forms the same upper-sieve estimate O(X/(p^a L²)) as in the small-product cutoff. At p≥5 these two residues are both nonzero, and at the other sieve primes the local factors are the usual twin ones. Dropping the order restriction in this range and using Σ_(p^a≤Y) (log p)/p^a≪1+log Y bounds the normalized contribution by O(X(1+log Y)/L³). Set Y=(D+1)^2 L^4, which obeys the power constraint for sufficiently large X in this range of D. Add the symmetric bound when the other mark has the exceptional prime.

## Scope

This only removes the short-order **factors of physical mark moduli**. It does not rule out other sparse carry codes, correlations even for high-order factors, or bias in a prescribed digit fiber. The estimate is an unconditional absolute upper bound on a discarded part of the actual-prime-weighted sum, not an evaluation of the remainder. The large-order prime-weighted triangle test remains open.

The [Gilbreath Mersenne hidden-address construction](https://github.com/eliottcassidy2000/math/blob/8995dd69c3f3326925ceb7fcc0c404323dfd23ff/research/gilbreath-homometric-word-pairs-hide-independent-mersenne-gap-bits.md) has a related distinction: a chosen recurrent register can hide a bit exactly. It does not follow that those named addresses dominate statistics over the arithmetic objects themselves.
