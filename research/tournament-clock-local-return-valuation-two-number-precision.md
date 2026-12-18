# One local return table replaces all weighted gcd levels at a fixed parameter

The [weighted mixed-phase ideal](./tournament-clock-integral-mixed-phase-weighted-return-ideal.md) compresses a bank of unequal requested congruence depths by taking a gcd at each level. At a fixed parameter over Z_ℓ, all repeated-period checks can instead be priced with **two valuations and one residue return index**, even at ℓ=2. This is a local precision statement for a transfer recurrence.

Let M∈SL₂(Z_ℓ) be the period monodromy in the initial Dirichlet coordinates, b its off-diagonal entry reading departure from the initial line, and Δ its trace. Set S₀=0, S₁=1, S_(n+1)=ΔS_n−S_(n−1). The first positive r with ℓ|S_r exists: the reduction of M has finite order, and if the reduction is scalar the recurrence itself has S_n=n times a unit power. More intrinsically the return indices of the companion matrix with trace Δ form the subgroup rZ, because its off-diagonal entry is a unit. Thus S_n is a unit for r∤n.

For r|n the exact law is
```
v_ℓ(S_n) = v_ℓ(S_r) + v_ℓ(n/r).
```
Set v(0)=∞. Since the return polynomial is b S_n, one obtains v(b) alone if r∤n, and v(b)+v(S_r)+v(n/r) otherwise.

## Proof, including the dyadic case

By Cayley–Hamilton, write M^r=tI+S_r M with t=−S_(r−1). Here t is a unit because the matrix has determinant one and is scalar mod ℓ. To avoid dividing by a possibly nonunit b, apply the following calculation first to the trace-Δ companion matrix, whose off-diagonal b is a unit. For n=rk, expand (tI+S_r M)^k. Dividing the off-diagonal by that unit yields a first term k t^(k−1) S_r and correction terms
```
binom(k,i) t^(k−i) S_r^i S_i  for 2≤i≤k.
```
Let s=v(S_r)≥1. The valuation of each correction exceeds v(k)+s whenever (i−1)s−v(i)+v(S_i)≥1, because i·binom(k,i)=k·binom(k−1,i−1). This holds for every odd ℓ. At ℓ=2 the only possible exception is i=2 and s=1. If Δ is even then S_2=Δ is even, restoring the strict inequality. If Δ is odd then r=3 and S_3=Δ²−1 is divisible by 8, so s=1 is impossible. If S_r=0, Cayley–Hamilton makes M^r scalar exactly and all multiple returns vanish. The formulas now hold for the original monodromy with arbitrary b via (M^n)_off=b S_n.

## Mixed precision consequence

Keep the highest-demand anchor of each occupied phase. At a repeated physical mark s in that phase, let the requested depth be k_s and the period gap from its anchor be n_s (use absolute value if the anchor is later). Conditional on all anchor congruences, transfer conjugacy in the quotient modulo ℓ^k_s identifies that departure check with the initial line departure for M^n_s up to a unit. Therefore all repeat checks reduce to two thresholds:

* v(b) ≥ max k_s over n_s not divisible by r;
* v(b)+v(S_r) ≥ max [k_s−v(n_s/r)] over n_s divisible by r.

An empty maximum imposes no constraint. This evaluates a specified local parameter; unlike the weighted gcd theorem it is not a replacement by a short universal mark ideal over the parameter ring. The size of the requested exponents or the number of precision levels does not add more valuation quantities.
