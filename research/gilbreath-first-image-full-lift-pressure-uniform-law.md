# All lift moments of the Gilbreath first-image automaton

Use [Erdős's marked transfer function](https://github.com/eliottcassidy2000/math/blob/dce59a63fb286f48e2407fe8e201d72ab3fcf17f/research/erdos-gilbreath-first-image-weighted-lift-spectrum.md), which weighs an output with k doubled decisions by w^k, and the [uniform-output entropy calculation](https://github.com/eliottcassidy2000/math/blob/0948e4643a5e50062403731ebe671489b64083bf/research/gilbreath-first-image-uniform-output-lift-entropy-rate.md). Fix the boundary and sample attainable output words of length n uniformly. In the order n→∞ first, H→∞ second, the entire log moment rate of k is
```
lim_H lim_n (1/n) log E exp(sk)
  = log [integral_0^1 exp((s−log 2)x) dx / integral_0^1 exp(−(log 2)x) dx].
```
This is a statement about limiting pressure, not independence of the decisions.

Proof. For w>0 write z_H(w)=1/lambda_H(w) for the positive Perron root in the generating-function variable, and set z=c/H. In both parities of H the denominator equation converges to
```
1 = 2c integral_0^(1/2) exp((w−2)cx) dx,
```
because R=(1−z)/(1+(1−w)z)=1+(w−2)c/H+O(H^(-2)). The left side of the original sum equation is a power-series transfer at the Perron point; alternatively bracket its first positive root directly: on bounded c the right side converges uniformly to the strictly increasing limiting function, and there is no root near zero. The scaled root tends to c=2 log(w/2)/(w−2), with c=1 at w=2. The finite transfer is primitive (every class reaches zero, and zero reaches every class and itself), so growth at fixed H is lambda_H(w) for any entrance. Taking the ratio lambda_H(exp(s))/lambda_H(1) gives the identity.

The limiting function is the log moment generating function of the probability density (2 log 2)·2^(−x) on 0≤x≤1. Its first two derivatives at s=0 are 1/log 2−1 and 1/(log 2)^2−2, respectively. These are also limits of the first two derivatives of the fixed-cap long-word rates: the scaled denominator equations and their first two derivatives converge locally uniformly where w>0, by the same Riemann-sum calculation, and the limiting root is simple. At fixed H these derivatives equal the limiting mean per slot and variance per slot: the finite Perron eigenvalue is simple, so the analytic leading eigenprojection gives log moment rate with an additive O(1/n) error locally around zero, with the same bound on its first two derivatives.

This also supplies exponential upper-tail bounds by tilting the named double-lift register instead of replacing it by its mean. The order of limits matters. No assertion about prime-legal cooling or the prime-2 anchor follows.
