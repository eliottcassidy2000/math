# One integral fixed-axis repair from at most four Euler pairs

The [two-projector construction](https://github.com/eliottcassidy2000/absolute-shtuka/commit/79b8e3818642c11a5097f372b80d59f2df286b45) admits a bank of repairs and selects a surviving pair after the prime. The bank can instead be combined into **one** integral recipe before the prime, with the same worst-case homogenization degree 2d and no new selector exclusion. Its derivative is a unit at every rational unit slope at every originally eligible squarefree reduction. This is a slope repair, not a common value of the carry across primes.

## Four pairs suffice for coverage

Let F be the integral homogeneous binary form of degree d≥3 used by the source, write f(t)=F(t,1)=t^u g(t), and let E be the shifted support of g, of width w. On the unshifted support keep only the low indices {0,1} and high indices {d−1,d} that actually occur. Keep all cross pairs between these two shores; there are at most four. At any original good reduction the low shore retains a coefficient, since otherwise X² would divide the reduced form. Similarly the high shore retains a coefficient since otherwise Y² would divide it. The shores are disjoint at degree at least three. Therefore some retained pair survives simultaneously even if the closest pair, the two endpoints, or any particular preselected pair dies.

## Align the monomials before taking the integer gcd

For a shifted pair a<b the earlier construction gives integral multipliers A^(a,b)_j, indexed by 1≤j≤m−1 with m=|E|, and the exact rational identity
```
Σ_j A^(a,b)_j D^j L_f = C_ab t^b,
C_ab=(b−a) k_a k_b,   k_a=c_a∏_(e in E\{a})(a−e).
```
Here D=t d/dt and L_f=Df/f. Let B be the largest shifted high endpoint in the bank. Multiply each identity by t^(B−b) so the outputs have the **same** monomial. Compute integral coefficients λ_ab with Σ λ_ab C_ab=γ, the positive gcd. Then
```
A_j = Σ_(a,b) λ_ab t^(B−b) A^(a,b)_j,
Σ_j A_j D^j L_f = γ t^B.
```
The earlier support E ∪ (E+(b−a)) shifts into (E+B−b) ∪ (E+B−a); the degree is at most w+B−min a≤2w. At p>d+1, all named exponent differences are units. A surviving original pair makes one C_ab a unit, which forces their **fixed** gcd to be a unit. This does not invert γ, divide by an evaluation, or choose an outer multiplier after reduction. Without monomial alignment an integral linear combination need not be a unit at all slopes.

For the first Witt carry H_p use the single mark `J_p=H_p+Σ A_j^p D^j H_p`. At a prime-field unit nonroot, its slope derivative is −f(t)^p γt^B by the existing differentiated carry identities. At a simple unit root, all positive-order corrections to that derivative vanish because p>d+1 and j≤d; the original (Df)^p survives. For example the degree-five coefficient list (11,13,1,2,13,11) is squarefree at 11 and 13; different shores survive in the two reductions, and the integral bank gcd is 576, a unit at both.

## Original outer window, and height of the fixed recipe

Homogenize the coefficient 1 and every A_j together to M≤2d. The prior projector calculation pays ordinary charge at most d+M+(m−1)(d−1)/p and discounted charge M max(τ_X,τ_Y)+d(1+s)λ+(m−1)Δ_τ/p. These are exactly its bounds with M≤2d and jet order at most d, so the same original outer window pays the combined mark, with the same unit P₀ and marks on the two axes. Integer scalars λ_ab cost no monomial weight in these source rows. This reasoning does not replace the original terminal membership with an unrestricted ideal, and does not claim a fresh Lean build.

There is a direct finite coefficient-height bound before reduction. If H=max |c_e| and N≤4 is the number of pairs, put C=H²w^(2m−1). Each |C_ab|≤C. Normalize the Bezout coefficients other than the first modulo |C_1|/γ, absorbing the changes into the first. Then their absolute values are ≤1+NC/γ. A binomial coefficient bound on the coefficient of v^j in the Euler projector gives |[t^e]B_(a,j)|≤H(w+1)^(m−1); multiplying by k gives
```
max_j ||A_j||∞ ≤ 2N(1+NC/γ) H² w^(m−1)(w+1)^(m−1).
```
This bounds the *fixed rational recipe*, not the height of a common global higher Witt lift. In particular the Fermat-quotient constant of H_p remains prime-dependent. It can be removed in a local **difference of two reads**, but not identified across primes just because their derivatives share this formula.

The [replay](../04-computation/roth_euler_pairs_one_integral_no_added_blocker_20261215.js) reconstructs the actual carry coefficients modulo p², checks 14,224 residue slopes including 702 unit roots, and sees 92 reductions where at least one retained pair dies despite the common repair surviving.

Archive routes: [two named Euler projectors](https://github.com/eliottcassidy2000/abstract-structures/commit/e87e9dd08b5943a816c911cab6da058113be117a) and the [six-slot named carry atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/4a1e13b35c610988a1f7e70de8188a1f7b694e8) separate support from a common realization; the [weighted staircase translation](https://github.com/eliottcassidy2000/translations/commit/c88b31a98d24f18a5fdb5234680259f1acf6) and [named Newton repair docket](https://github.com/eliottcassidy2000/each-problem/commit/234a381f09e00ca19f33a073957805771062b023) retain the original caps. The [fixed-axis numeral record](https://github.com/eliottcassidy2000/numerology/commit/7a45d58b0115828e8f755c6553392cbda6a86381) is a coincidence, not an algebraic deduction.