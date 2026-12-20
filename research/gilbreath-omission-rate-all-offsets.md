# The folded omission rates hold for every offset, with a dyadic staircase

[Euler's paired-versus-folded rates](https://github.com/eliottcassidy2000/math/blob/34be4387921de5e80a74d44ea59dfe54b582eed6/research/euler-gilbreath-omission-gaussian-fold-rate.md) are exact when the number j of omitted three-quarter reads is a power of two. They extend to **all j**, with Q=the next power of two at least j replacing j in both rates. The statement is in the same iterated limit: take the critical row-length limit for fixed omission count first, and then j→∞.

Take λ>0 fixed, v=2λ/Q, G_i independent N(0,v), and C(Q,j) the prefix monomial code. [The finite-omission law](https://github.com/eliottcassidy2000/math/blob/deffbbf2809956cdbb4874347ba4c108cb920088/research/gilbreath-three-quarter-minus-one-folded-critical-window.md) gives the extra likelihood
```
B = 2^(−j) Σ_{h∈C(Q,j)} ∏_i exp((−1)^h_i G_i−v/2).
```
Compare to independent folding, B₀=∏_i exp(−v/2)cosh(G_i), which is exactly the power-of-two law with Q omitted reads. Then
```
||B−B₀||₂=O_λ(Q^(−1)).
```
In particular the TV cost of erasing the extra component is λ/sqrt(πQ) to leading order, and its improvement in TV against uniform when joined to the independent paired signal is λ^(3/2) exp(−λ/8)/(sqrt(2π)Q) to leading order, even for nondyadic j.

## Why the nondyadic constraints cost a smaller order

Expand each exponential as even part A_i=e^(−v/2)cosh(G_i) plus signed odd part D_i=e^(−v/2)sinh(G_i). By averaging over the code, the surviving subsets are exactly those in its dual C(Q,Q−j), by the monomial inner-product calculation in the finite-omission law. Distinct subsets give orthogonal terms since E[A_i D_i]=0. Moreover E A_i²=cosh v and E D_i²=sinh v. Thus
```
E(B−B₀)² = (cosh v)^Q Σ_{s∈C(Q,Q−j), s≠0} tanh(v)^weight(s).
```
For dyadic j the sum is empty. Otherwise Q/2<j<Q, so every dual pattern repeats on both halves. The half pattern lies in a prefix bank omitting at least the highest monomial, so has even weight and, if nonzero, weight at least two. Writing x=tanh(v)^2=O_λ(Q^(−2)), bound the sum by the binomial tail Σ_{w≥2} binom(Q/2,w)x^w=O_λ(Q^(−2)). Also (cosh v)^Q stays bounded. This proves the comparison.

For erasure TV, the reverse triangle inequality bounds the difference from Euler's result with Q omissions by ||B−B₀||₁/2=O(Q^(−1)). For testing TV retain the paired likelihood A=exp(G−λ/2), G~N(0,λ), independent of these variables. Put f(b)=(1/2)E|bA−1|. As in Euler's proof, f''(b)=p_A(1/b)/b³ for b>0, which is bounded on [0,∞) by lognormal decay at both ends. Both extra likelihoods have mean one, so the linear term f'(1)(B−B₀) cancels. The difference of their testing TVs is then at most
```
O_λ(E[|B−B₀| (|B−1|+|B₀−1|)]) = O_λ(Q^(−3/2))
```
by Cauchy–Schwarz and Euler's second-moment estimate for B₀. Hence this difference cannot affect the leading 1/Q term. The role of the next dyadic size is structural, not a rounding convention: partial extra constraints begin at weight four and are too weak to change either leading rate.

## Archive transfers

- [Ramified root quotient](https://github.com/eliottcassidy2000/math/blob/a3ba4157de135e72878977d99f8900081465bbe6/research/y555-triflection-toda-transfer-and-ramified-root-quotient.md): low aggregate traces can agree because an extra block only enters through higher-order observable marks. Here the missing lower-weight terms can be proved from the exact dual, not just checked in a census.
- [Noisy Rule 30 collar](https://github.com/eliottcassidy2000/math/blob/948c3f3f10bcb3927225731928e199ef47be083e/research/rule30-time64-depth12-adaptive-one-wrong.md): use the marked branch for the residual cost, rather than comparing undifferentiated global budgets. Here the comparison is against a shared paired likelihood, not a fresh uniform experiment.
- [Quadratic tournament contacts](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b856b52127bd799516b55da): count unfinished and completed patterns separately before summing. Here orthogonality makes the first surviving completed pattern weight four.

This concerns the independent-residue Gaussian experiment and is not an estimate for prime gap data.
