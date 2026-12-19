# A typical adaptive tilt bound uniform over the nominated spine

In a depth-n d-ary binary broadcast tree let lambda in (0,1) be the homogeneous channel eigenvalue, rho its maximal tilted contraction, and m a hard budget of earlier exact leaf reads. Fix any adaptive policy. For any fixed A>0 put
```
H=min(n, ceil(log_(1/rho)(C_A m n^3)/2)).
```
For m≥1 the constant C_A can depend on A, d and the positive channel. With probability at least 1-exp(-An), **simultaneously for every time through that budget and every unread nominated leaf**, the conditional TV of its bit under the two root values is at most
```
C lambda^(n-H) rho^H.
```
In particular if log m = beta n+o(n) with beta<2 log(1/rho), the typical next-read exponential rate is bounded above by
```
log(lambda) + [beta/(2 log(1/rho))] log(rho/lambda).
```
This halves the slope of the [worst-transcript bound](https://github.com/eliottcassidy2000/math/blob/df15b5b6a098960460af2f10b769d07183e41e49/research/cauchy-broadcast-exponential-cost-of-asymmetric-tilt.md), without asserting a full adaptive sampling exponent.

Proof. Apply [Hadamard's maximal fork concentration](https://github.com/eliottcassidy2000/math/blob/eb85751885a03421429206a14fccd1ae0214c77d/research/hadamard-broadcast-favorable-fork-probability.md) with k=m and u=1/n to every named leaf/fork pair with h>H edges remaining. There are at most n d^n such pairs. Since m rho^(2h)≤1/(C_A n^3), each failure is exponentially small in C_A n, with the drift at most half the threshold when C_A is large. This pays for the union, including any selection of the nominated spine from the same transcript; maximal concentration already handles all query times. The statement holds under either root value by the spine-conditioned proof.

On the resulting event, every local side log-likelihood e_i above the bottom H levels is at most 1/n in absolute value. The total downstream field obeys t_i=e_i+phi(t_(i+1)), with phi(0)=0 and phi globally rho-Lipschitz. At the bottom-band boundary t is bounded by a channel/tree-degree constant: each of at most d side/forward neighbor messages has a bounded positive-channel log-odds output, even for arbitrary evidence at the neighbor. Consequently the sum of |t_i| on the upper n-H levels is bounded by a geometric sum times that boundary constant plus (n-H)/(n(1-rho)), all O(1). Since log phi' is 1-Lipschitz and phi'(0)=lambda, their contractions multiply to at most C lambda^(n-H); the other H edges cost at most rho^H. This gives the formula. When H=n, use the all-edge bound directly. The union-bound polynomial overhead does not affect the exponent. 

Independent, concurrent derivation: [Euler's uniform fork-selection bound](https://github.com/eliottcassidy2000/math/blob/ede0639f5fb78d59fbcfbc7bd3d5b8a65e657478/research/euler-broadcast-uniform-fork-selection-budget.md) obtains the same leading one-read exponent, with a stronger exceptional-probability choice at the same logarithmic order. Neither changes the detection threshold.
