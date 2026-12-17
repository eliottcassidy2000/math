# Two offsets on a polynomial rail: the exact finite-wheel criterion

Continue the [permutation-prime criterion for one offset](https://github.com/eliottcassidy2000/math/blob/3ff7b839d2383b3a4d908110fda82de920934e4b/research/gilbreath-polynomial-prime-checkpoint-cubic-permutation-wheel.md) and the [forced-switching quadratic example](https://github.com/eliottcassidy2000/math/blob/0a5119f69600e87d9815ab197a14838e93cb0de8/research/gilbreath-quadratic-checkpoints-forced-switching-two-offsets.md). Fix a polynomial f, offsets E={e0,e1} and a finite set W of distinct wheel primes. A run survives if at each checkpoint j it can choose either offset giving a nonzero value beta+f(j)+e_i at every wheel prime.

The wheel gives a uniform cap over all intercepts beta **if and only if** one of the following holds:
1. It contains at least two permutation primes for f.
2. It contains a permutation prime p0 dividing e1−e0.
3. It contains one permutation prime p0 and some other prime p at which I_p ∪ (I_p+(e1−e0)) is the entire field, where I_p is the image of f modulo p.

In case 1 a product of two permutation primes suffices as a forbidden checkpoint window. In case 2 p0 itself suffices. In case 3 the product p0*p suffices. The values must exceed the wheel primes to apply these wheel conclusions to an actual-prime list.

## Why it is exact

At a fixed p and intercept beta, offset i can be blocked at some residue j exactly when −beta−e_i is in I_p. Both offsets can be blocked at the same residue by the same prime only if e0=e1 modulo p. Choices of j at distinct primes are independent by CRT. To block a checkpoint, it suffices either to block both with one prime or to block one with each of two different primes.

A permutation prime can block either offset, regardless of beta. A second prime is guaranteed to block *at least one* offset at some j for every beta exactly when the two image translates cover its field. This proves sufficiency in all cases.

If there is no permutation prime, choose beta independently at each prime so that offset e0 is never blocked. If there is exactly one permutation prime p0 and none of the listed cases holds, choose beta at each other prime so that **neither** offset can ever be blocked; these choices are available precisely because neither union of two shifted images is full. Then choose beta arbitrarily at p0. The offsets are distinct modulo p0, so at most one is blocked there at any j. CRT assembles one global intercept, and a switching choice survives at every checkpoint.

There is a useful exact test for any finite offset alphabet, although it is no longer a two-case formula: for each prime choose at most one offset residue class whose negated, beta-shifted representative lies in I_p. The window stops exactly when a selection covers E. Then quantify over all beta residues independently at the given primes. This is the same named-class covering problem that appears in composite guards, with the roles of time and intercept separated.

## A cubic example where a nonpermutation prime matters

For f=j³+j the only permutation prime is 3. Take E={0,1}; the offsets are distinct mod 3, so the prime 3 alone merely forces switches. Mod 5 the image is {0,2,3}, which is not full, but its union with its translate by 1 is all five residues. Hence the 3×5 wheel kills the two-offset rail within every 15 checkpoints, for every beta. This is a strict improvement over the sufficient rule requiring two permutation primes, and it uses a nonpermutation prime essentially.
