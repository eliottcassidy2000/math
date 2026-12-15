# Marked necklace coefficients recover the blind first ghost

This combines the [all-return integer Witt obstruction](https://github.com/eliottcassidy2000/math/blob/51e59a59f03de72074bb5766fd6182361217b6c8/research/witt-necklace-all-finite-gluings-no-global-integer-height.md) with the [depth-one order and exceptional-prime ledger](https://github.com/eliottcassidy2000/math/blob/6464f5e6dc64ea39a094c2a5dd8015ab05c0d8f2/research/witt-obstruction-torsion-and-exceptional-primes.md). It shows exactly what deeper **marked coefficients**, as opposed to additional unmarked returns, buy.

## 1. Which coefficients actually measure the missing direction?

Work over the coefficient ring R = the product of Z_p, with the identity Frobenius lifts. In the completed necklace coordinates a_n the ghost is G(n)=sum_{d|n} d a_d. Fix integral higher ghosts G(n), n>1, arising from compatible integral prime return charts. Their profinite lifts are the first ghosts x in the coset x0 + product_p p Z_p: the prime ghost congruences are the only ones involving x. Frobenius F_b sees G(bn) so **every** b>1, including all prime powers, remains blind to the choice inside that coset.

On this fiber a change by h in the first ghost changes a_n by μ(n)h/n. Proof: apply ordinary Möbius inversion to n a_n, all higher ghosts cancel. For squarefree n the indicated quotient exists in R since h is a multiple of every prime; for nonsquarefree n the change is zero.

At the p component, the marked coefficient a_p satisfies x=G(p)−p a_p, so recording a_p mod p^(k−1) is *exactly* recording x mod p^k, given the return data. More generally every squarefree coefficient with p|n is the same sensor up to a known affine unit: multiply by n/p before comparison. When p does not divide n a mark at the same precision buys one fewer digit, and a nonsquarefree mark buys none at all. Each extra digit of x has p independent possibilities in this fiber, so a bank of scalar F_p-valued reads needs at least k−1 replies for guaranteed recovery, even adaptively. The single named a_p read to k−1 digits attains the information lower bound. This is a genuine new observable on the same fiber, not a new Frobenius chart.

## 2. Exact annihilator at arbitrary depth

Let k_p≥1, allowing k_p=∞, and A_k=(product_p Z/p^(k_p))/diag(Z), with Z_p at depth ∞. For a representative r define e_p=min(k_p,v_p(d r_p−c)) whenever c/d is a reduced rational, d>0. For the finite case the capped valuation is independent of a representative.

A class can have finite order only when its reductions mod p eventually agree with one rational c/d, and this rational is unique. With this rational, its order is exactly
```
d * product_p p^(k_p − e_p).
```
Interpret ∞−∞ as 0, ∞ minus a finite value as infinite order, and infinitely many positive exponents as infinite order. If the eventual rational does not exist, the order is infinite.

Indeed an annihilator m gives m r_p = z at all places to the indicated precisions. Outside primes dividing m this identifies z/m with the eventual rational mod p. Uniqueness follows since a nonzero cross-determinant cannot have infinitely many prime divisors. Thus d|m and z=(m/d)c, making the condition precisely p^(k_p)|(m/d)(d r_p−c) for finite k_p, with equality in Z_p for infinite depth. This proves necessity and sufficiency, including primes dividing d: because c is coprime to d one always has e_p=0 there. Exact finite-condition minimality was checked on 16800 structured examples with five primes, three depths, signed numerators and nontrivial denominators.

For uniform depth k, suppose the class has finite order m_k. In **every** torsion lift to depth k+1,
```
m_k * rad(m_k) divides m_(k+1).
```
This is sharp: preserve any already defective digits and set each other prime's next digit to the rational reduction. At a defective prime p, e_p is already strictly below k, so it cannot improve at the next precision. The same argument is compatible at all levels; over a fixed nonzero torsion depth-one class of order m the exact minimal order at depth k is m rad(m)^(k−1). For the −1/2 example it is 2^(k+1), independent of the chosen reading over 2 if the odd readings are kept exact. A lift can also acquire extra defective primes, or infinite order at finite depth.

At infinite depth the quotient is Z-hat/Z and it is **uniquely divisible**: to divide by m choose an integer shift making the profinite representative divisible by m, by CRT. If m x is an integer, p-adic integrality at all primes dividing m forces x to be an integer. Also lim_k A_k=Z-hat/Z: successive representatives can be made compatible by adjusting each with an integer, while an integer correction at any stage is unique because the diagonal Z injects at every depth. In particular a nonzero finite-depth torsion defect cannot be killed at every marked depth by one fixed integer. Taking the inverse limit does not commute with throwing away torsion.

## 3. Height and audit of the released proof

Take finite torsion order m and a finite set of finite-depth reports with modulus product M. Any matching integer x satisfies M|(mx−mc/d). Once the set contains a report excluding x=c/d (automatic if c/d is not integral), |x−c/d|≥M/m. This is a useful cut for a finite row: a denominator and an exceptional mark enter in different ways. A finite list of low-height *return ghosts* alone need not control this quantity.

The [pinned frame operation in Project 11](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M53904.lean#L21-L41) really multiplies named Witt columns by the frame matrix before evaluation. [The exact local shear audit](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ad158605c268680e9d840e8f2c6a46a10b878878/notes/rational_abc_witt_shear_exact_jet_depth_and_prime_target_20261215.md) showed that the first sensitive read for a digit at level s is a *named Hasse coefficient* of weight p^s. It is not an iteration of a first derivative. [The capped four-Euler-pair repair](https://github.com/eliottcassidy2000/math/blob/64b9509b2c12a9bf6052423849ad69e2cf607fab/research/roth_euler_pairs_one_integral_no_added_blocker_20261215.md) gives one bounded integral recipe for the derivative, but explicitly leaves the prime-dependent Fermat-quotient constant. The sharpened deobfuscation test is to track a named coefficient detecting that constant before specialization, or prove that the actual terminal observable factors through the quotient by it. Adding unmarked higher returns cannot implement either route in the necklace model. No map identifying the released donor ring with this model is asserted.

Three separate archive mechanisms were useful: the [knight staircase chart](https://github.com/eliottcassidy2000/math/commit/9fc108afe099fb6f0bd3f5e4c922895a8a6b60f0) retains a named index-five coset instead of just the two geometric axes; the [nine-phase affine cut](https://github.com/eliottcassidy2000/math/commit/9ae688f58c1271f944e07cc3227e170e3c232d7a) aggregates by direction only after testing which original directions the quotient kills; and the [Golay centroid clock](https://github.com/eliottcassidy2000/math/commit/a54fbf1d8fa9bf09cb26c4d3c058846d91c81e1c) imposes a physical bank constraint beyond abstract orbit coverage. These suggest three distinct checks: recover the actual index, locate the dead directions, and keep feasibility constraints on the realization. They are not identifications of the three models.
