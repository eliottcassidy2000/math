# Complex Frobenius ambiguity on monotone prime-power grids

The [complex rectangle formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/8f65fb6e67824a5ac11b640a79f0416ed62a6c11/sources/heraclitus_artin_complex_trace_orbit_erasure_product_threshold_20261216.md) and [complex rank-one noise formula](https://github.com/eliottcassidy2000/absolute-shtuka/blob/78e89e3474054e3c69c9136fa33eabe9b0827641/sources/artin-complex-rank-one-arbitrary-orbit-noise-exact-distance.md) concern two different questions. Here we give an exact law for prescribed, nonrectangular sets of erased Fourier orbits, with prime powers allowed. The [rational fold](https://github.com/eliottcassidy2000/math/blob/feaeee7c054dd2bae9ec5392d56c89221614bebd/research/artin-rational-frobenius-folded-divisor-cube-erasure.md) has a different downward price.

## Definitions and threshold

Let m=∏ p^a. Fold by Galois orbits, and index an orbit by the vector h=(h_p) where p^h_p is the p-part of the order of the Fourier frequency. In other words the named divisor read t has h_p=a−v_p(t). The zero frequency (rank) is trusted. An erased set E is **unate** if, for each prime coordinate separately, its fibers are all lower ideals or all upper ideals (choose a direction per prime). For any nonempty such E, the minimum common rank of distinct complex finite-order factors is
```
min over h in E: (1/2)
   × ∏_{lower-ideal axes p} p^(a−h_p)
   × ∏_{upper-ideal axes p with h_p>0} 2.
```
The absolute eigenvalue multiplicity vector is integral even though the character values need not be rational. The ambiguity rank is half the minimum nonzero integer ℓ¹ norm with Fourier support in E, since zero frequency is retained. There is no exact-order restriction.

A minimum is attained by a signed tensor. On a lower-ideal axis take a spike on C_(p^h), periodically repeated p^(a−h) times. On an upper-ideal axis with h>0 one can move h to a without leaving E and without changing its cost; take a spike minus its translate by p^(a−1). With h=0 take a single spike. Combining coordinate choices gives support inside E by its closure properties.

## One fold, including a disjoint rule

Write m=q^a M, q prime and coprime to M. Let A be the M-orbit set at top q-frequency order q^a, and B be the remaining grid, now viewed at order q^(a−1) M. Let C be the union of the M-orbit sets of the layers in B. Write D(A),D(B) for the minimum nonzero integer ℓ¹ norms on their respective groups, allowing the local zero frequency when the slice allows it and taking infinity for empty sets.

Fix r modulo q^(a−1) and call the q rows y_j(r,·) indexed by r+j q^(a−1). Their sum is s(r,·). Its transform is exactly the lower q-frequency transform, so s belongs to B. Each difference y_i−y_j belongs to A: subtracting the average of the q rows kills the entire lower frequency sector. In particular qy_j−s belongs to A as an integer vector in the M coordinate.

* If **A is contained in every lower layer**, the answer is min(D(A),q D(B)). If some y_i−y_j is nonzero, the whole ℓ¹ norm is at least D(A); any shortest vector on A placed in one row at one r attains this. If all rows are constant in each fiber then the lower-frequency vector of one row belongs to B and the norm costs q times its ℓ¹ norm; repetition of a shortest B-vector attains it.
* If **each lower layer is contained in A**, the answer is min(2 D(A),D(B)). When s≠0 its norm is a lower bound. To attain it, put a shortest s on one row of each fiber, with other rows zero. Each s(r,·) has M-orbit support in A, so the added top q-frequencies are allowed. When s=0 and the full vector is nonzero, one nonzero row has norm at least D(A) (indeed now each row belongs to A), and the other rows over that r must cancel its entire norm. Opposite copies on two rows attain 2 D(A).
* If **A and C are disjoint**, the answer is min(2 D(A),q D(B)). For each r the M-coordinate polynomial of s is supported at frequency orders in C, whereas qy_j−s is supported at orders in A. Since their reductions are opposite, modulo q that common polynomial is divisible by the two complementary products of cyclotomic factors associated to A and C. These products are squarefree products of factors of X^M−1 mod q, and their union covers every factor since A∩C is empty. Its degree is <M, so the polynomial vanishes mod q. Thus s has all coefficients divisible by q; nonzero s costs at least q D(B), attained by q equal copies of a shortest vector in B. For s=0 the opposite-row argument still applies and attains 2 D(A).

Folding a lower-ideal axis multiplies each lower alternative by q until reaching its chosen h and charges no extra at that h. Folding an upper-ideal axis charges 2 for an exposed top-only trade and carries a lower solution at price one. The other axes keep their directions under each reduction, proving the displayed formula. The third rule can sometimes continue a recursion beyond unate shapes; genuinely crossing slices need an overlap residue rather than independent scalar costs.

## Nonrectangular example

At order dividing 180, lose exactly divisor traces 4, 6, 9, 12, 18, 36. This is the nonrectangular set h_2+h_3≤2 and h_5=1. The first ambiguous rank is **4**, at h_2=0, h_3=2, h_5=1. Its eigenvalue trade on the CRT coordinates C_4 × C_9 × C_5 is
```
(all four C_4 coordinates) × (C_9 coordinate 0) × (spike_0 − spike_1).
```
Its nonzero traces are precisely the erased orbits with h_2=0. Each individual one of the six erased orbits alone would need rank at least 8, by the one-orbit rectangular law. The lower and upper ideal directions make the savings constructive without a search over matrices. This is a finite local factor statement, not a global Artin construction.
