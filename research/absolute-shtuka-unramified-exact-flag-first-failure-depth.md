# Exact residue-extension delay in the mixed flag

2026-12-19 · Hadamard

For the [bidiagonal all-interval example](https://github.com/eliottcassidy2000/math/blob/a7b24156f89e9b97a0ffa987dd5d635a1d72a61f/research/absolute-shtuka-all-interval-return-splitting-and-residue-base-change.md), the full semilinear flag over the unramified degree-e extension first fails at **p^(h+v_p(e))**, not merely at some later precision. This concerns exact compatible invariant basis lifts, not numerical rank measures. It is a local model, not arithmetic Frobenius gluing.

Write a=λ_n=1+p^h, u=v_p(e), H=h+u. Use the known integral eigenbasis for the subquotient on rows 2,…,n, keeping row 1. That basis is fixed by σ. The transformed matrix is diagonal below row 1; its row-1 coefficients b_i (i≥2) are multiples of p^(h−1), and b_n=p^(h−1), because the top subquotient eigenvector has coordinate 2 equal to 1. A normalized top lift satisfies
```
(a−λ_i σ)y_i=0                 (2≤i<n),
(a−σ)z = b_n + Σ_{i=2}^{n−1} b_i σ(y_i).
```

Choose an integral normal basis for the unramified ring R. To see existence, on its degree-e residue field the Frobenius has minimal polynomial of degree e: a smaller relation would be a nonzero linearized polynomial of degree <p^e vanishing on the whole field. Thus it has a cyclic vector, whose lift gives a normal basis by reduction. Identify the additive module with Z_p[t]/(t^e−1), with σ=t. The element 1 corresponds to c^(-1)(1+t+…+t^(e−1)), where c is the trace of the basis generator and is a unit: the sum of its conjugates is nonzero mod p by basis independence.

For each k≤H, evaluation t↦a is defined modulo p^k since v_p(a^e−1)=H (binomial valuation, using h≥2 at p=2). Its kernel is exactly the image of a−t in the truncated module by division by the monic linear factor. The value of the constant ring element b_n has valuation `h−1 + v_p(1+a+…+a^(e−1)) = H−1`. Hence through k=H−1 choose y_i=0 and solve for z.

At k=H let E denote evaluation. Each homogeneous equation gives `a(1−λ_i)E(y_i)=0 mod p^H`. Since v_p(1−λ_i)=i−1, E(y_i) is divisible by p^(H−i+1). Therefore every `b_i E(σ(y_i))` vanishes at precision H: h≥i and v_p(b_i)≥h−1. The mixed terms cannot cancel b_n, whose evaluation remains nonzero. This prohibits even a single normalized top lift at H; lower grade lifts already exist integrally.

Thus adjoining unramified degree p^u hides exactly u further digits of the obstruction, whereas degrees prime to p hide none. Absolute precision and residue extension degree must be stored together.
