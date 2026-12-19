# A binary suffix with 2H−2 ones propagates the entire cold interval

Write the old nonnegative integer right edge as b=(b_0,…,b_(n−1)), with max b_i≤H and H≥2. Suppose some suffix is binary and contains **at least 2H−2 ones**. Then every integer append in the old interval [0,1+Σ b_i] yields a binary apex and another *complete* cold interval [0,1+Σ c_i] on the updated right edge c. The width of the guaranteed append interval is the *full old sum*, not merely H. The number of binary ones in the new edge is not guaranteed to meet the same threshold.

This is an exact arithmetic explanation for the finite interval-propagation census in [the maximal-append note](./gilbreath-prime-two-maximal-safe-append-and-interval-propagation.md) whenever the old suffix has enough ones. It differs from [a shared guard for a batch of capped appends](https://github.com/eliottcassidy2000/abstract-structures/blob/42775245446f16504d6c437736c22f51982e1e0c/abstract-concepts/gilbreath-shared-binary-suffix-many-capped-appends.md): that test bounds the chosen gaps and certifies the apices in order, while this one certifies the entire next interval after a single, potentially very large gap.

## Proof

Let D begin the old binary suffix and W be its number of ones. For h∈[0,1+Σ b_i], use c_0=h and c_(i+1)=|c_i−b_i|. Set L=c_D. If h≥Σ_(i<D)b_i then no reflection is needed before D and L≤W+1. Otherwise some old prefix fold brings the height down to at most H; subsequent folds by values bounded by H keep it there. Again L≤W+1 since W≥2H−2. Processing W old ones lowers L one at a time until zero and then alternates; old zeros only hold the height. Thus c_n≤1.

The reverse complete-interval test starts at K=1 and processes c_n,…,c_0, accepting a value z≤K and replacing K by K+z. On the suffix c_D,…,c_n, neighboring heights differ by at most one; therefore all of it is accepted, since K is at least one more than the last accepted height. Moreover, just after accepting c_D,
```
K − c_D ≥ 1 + floor(W/2).
```
Indeed zeros in b can only add nonnegative repeated heights to the sum. If L≤W, the sum of the visited heights ignoring those repeats is L(L+1)/2 + ceil((W−L)/2); subtract L and add 1 to get the stated bound. If L=W+1, the visited heights descend to 1 and give an even larger bound. Hence K≥c_D+H. At every earlier position c_i≤c_(i+1)+H by the fold equation. This proves it is accepted, and after accepting it the updated K is at least c_i+H because the previous K was already at least H. Induction reaches c_0. For the old edge itself the complete-interval test also passes: run it through its binary suffix, giving 1+W≥H, then each earlier entry is at most H.

## Sharp with a positive hole at one fewer pulse

Take b=(H,H,1,…,1) with W=2H−3 ones. The old reverse test passes, and h=2H+1 lies in its cold interval. The new edge begins (2H+1,H+1,1,0,1,…,0), ending cold. The reverse test at the first height H+1 has K=H and fails. The largest hole is 2H+1 by the complete-interval hole formula,. It is also visible directly from the backwards interval rule: the accepted suffix gives [0,H], reflection by H+1 gives [1,2H+1], and reflection by 2H+1 gives [0,2H]∪[2H+2,4H+2]. Thus the positive hole 2H+1 is exact. This is an integer right-edge example, not consecutive primes.

For actual primes the remaining tasks are to bound the next half-gap by the total old guard and to show the new edge has enough binary pulses again. A maximal append can consume essentially all the pulses, so the propagation theorem is not an indefinite renewal theorem.
