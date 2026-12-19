# Quantitative fence for near anchors of different degrees

[The fixed-bank exclusion](https://github.com/eliottcassidy2000/math/blob/047423ebe62714a18417e6c95d3c98a1a807d222/research/erdos935-shared-remainder-one-no-local-obstruction.md#cross-degree-anchor-rigidity-the-finite-modulus-answer-is-not-the-global-answer) forbids different-degree anchors at large height if both coefficient banks are bounded. When one is an exact anchor, the second cannot even remain arbitrarily slowly growing.

Suppose X is the size of two integers of fixed nonzero difference h, written A u^d and B v^e, and use e an odd prime or 4. The bound below is valid for arbitrary positive A,B; d≥2 and fixed. Put t=Au. Then
```
t^d + A^(d−1) h = A^(d−1) B v^e.
```
Apply [Bugeaud, Bounds for the solutions of superelliptic equations, Theorem 2](https://doi.org/10.1023/A:1000130114331) over Q with no finite places in S. The polynomial has d simple roots, so the selected degree m' in that theorem equals e. Its absolute discriminant is d^d |h|^(d−1) A^((d−1)^2), and the coefficient multiplying v^e has size A^(d−1)B. The theorem therefore gives, with effective constants depending only on d,e,h,
```
log X << A^K B^L (log(2AB))^(2L),
K = 5de(d−1)^2 + (d−1)d²e,
L = d²e.
```
The prefactor involving the polynomial height costs only O(log(2A)) after taking logs, and X differs from t^d/A^(d−1) by at most a fixed gap, so the same estimate applies to X.

In particular, if A is bounded, every degree-e comparison at a *different* site requires its residual coefficient
```
B >> (log X)^(1/(d²e)) / (log log X)^2.
```
This follows by inversion when B is below log X; above that the inequality is automatic. B can be the d-independent coefficient left after stripping e-th powers, not the larger coefficient with every r-full remainder visible. Thus a single bounded cube anchor in the threshold-15 example forces any distinct near-fifth anchor to spend at least the 1/45 power of log X (minus the squared log-log factor). If the bounded anchor is a fifth power times bounded discard, at the other site the corresponding exponent for cubics is 1/75. These asymmetric exponents are separate from the equal-degree pair LP. They exclude slowly growing near-anchor banks, not all bounded-discard starts.
