# Exact supercritical limit for short affine returns

The [weighted orbit law](https://github.com/eliottcassidy2000/math/blob/983e1b5eac69e6cdd6602b7db8fda39fc04a4e90/research/absolute-shtuka-uniform-orbit-period-deficit-critical-rank.md) proves tightness at weight period^(−γ) when γ exceeds the defect rank b. In that regime the **entire unscaled period** converges in total variation, with an explicit normalized mass function. Assume as there that Q=M^N−I has an integral affine zero and its linear part has rank b≥1. Here N=u p^s is the small-precision full order, and Q is near identity at the required modulus.

For each n≥1 write (M^n−I)(x,1)=(B_n x−c_n,0). Define F(n) to be zero if the marked equation B_n x=c_n is not integrally solvable or if rank(B_n)>b. Otherwise put F(n)=p raised to the sum of its finite Smith valuations. Define
```
L(n)=Σ_(d|n) μ(n/d) F(d).
```
All L(n) are nonnegative, and the limiting probability of exact period n under weight period^(−γ), γ>b, is
```
n^(−γ)L(n) / Σ_(j≥1) j^(−γ)L(j).
```
Only indices with tame divisor of u contribute. The denominator is finite and positive.

**Proof.** Rank(B_n) is always ≥b: every fixed vector for the linear return at n is fixed by its lcm power with N. The kernel of the latter equals that of B_N, since the near-identity binomial law keeps the kernel for p-powers, and a prime-to-p power also preserves it by the invertible geometric sum. At fixed n the finite marked Smith test therefore gives
```
lim_(k→∞) p^(bk) Pr(T^n X=X mod p^k) = F(n).
```
An integrally inconsistent forcing is eventually excluded by a marked Smith digit. For a consistent forcing the fixed-point probability for all large k is p^(-k rank B_n + sum of finite Smith valuations). Finite divisor inversion gives the pointwise limit p^(bk) Pr(P_k=n)=L(n). In particular Σ_(d|N)L(d)=F(N)>0.

To pass to a probability limit, use the exact Haar shell bound of the weighted orbit law: for j=v_p(P_k)>s, W=k+s−j whenever P_k has this exponent. In the geometric Smith regime its Haar mass is at most C p^(−b(k+s−j)), and the same bound with a larger C holds for the finitely many low W shells. Multiplying by p^(bk) and the weight P_k^(−γ) bounds the entire j-shell by O(p^(−(γ−b)j)) uniformly in k. The tame factors lie in a fixed finite set. This summable majorant yields convergence in total variation and the stated finite normalization. For any desired accuracy, a finite list of marked Smith reads suffices, with a geometric certificate on the remaining mass.

For example at odd p with T(x)=(1+p)x, b=1 and F(p^j)=p^(j+1) for j≥0. The exact masses are L(1)=p and L(p^j)=(p−1)p^j for every j≥1. This gives an atom at period one and a geometric tail at positive p-exponents after tilting.

This is a local sampling law, not a height or cross-prime descent theorem.
