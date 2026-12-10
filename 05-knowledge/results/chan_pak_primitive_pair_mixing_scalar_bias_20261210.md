# Primitive-pair mixing leaves an exact scalar bias in tournament counts

Dec 10, 2026. The [frozen mixed-modulus discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796945570344929?thread_ts=1796941517.129339&cid=C0CR5PHT4LR) gives a uniform logarithmic word length, and its exact-length variance argument mixes the positive word on the appropriate primitive-pair orbit. This note computes what such mixing actually means for the **scalar**. The result is a law for uniform letter words in the stated engine, not for uniformly random tournaments, and not an exact-integer Hamilton count theorem.

Let \(m\) be odd and let \(M\) denote the word's terminal state modulo \(m\). For the stationary uniform measure on primitive pairs, restricting to one ternary rail when \(3\mid m\), apply a primitive linear row \(\ell\) (one coefficient a unit at each prime). At 3 take both row coefficients to be units, as for \(D+U\) and the gauged row \((c^{-1},1)\). Then the scalar's stationary law is a product over prime powers dividing \(m\). With respect to uniform mass on each \(\mathbb Z/p^k\mathbb Z\), its likelihood ratios are:

| local state space | \(p\mid r\) | \(p\nmid r\) |
|---|---:|---:|
| full primitive pairs at \(p^k\) | \(p/(p+1)\) | \(p^2/(p^2-1)\) |
| off-axis rail at \(3^k\) | \(3/2\) | \(3/4\) |
| axis rail at \(3^k\) | \(0\) | \(3/2\) |

In particular the exponent \(k\) is invisible to this bias. Conditional on the divisibility readings \(p\mid r\) for all \(p\mid m\), the scalar law is **exactly uniform**, just as uniform residues are conditional on those same readings. For a fixed-length positive engine with the stated uniform exponential state contraction, input-independent stationary relative error on all supported scalar classes is \(O(m^2\rho^n)\) for an absolute \(\rho<1\) (adjust constants for bounded steps). Thus all supported scalar counts among the \(2^n\) binary words are \(2^n\) times the explicit stationary masses, with multiplicative error \(1+O(m^2\rho^n)\). A frozen dyadic prefix merely fixes the other CRT coordinate and sets which rail applies. Exact-order engines with uniform block lists use the same statement, with \(2^n\) replaced by the count of block sequences and the rate supplied by their own block contraction.

## Counting the fibers

Write \(R=\mathbb Z/p^k\mathbb Z\). Any primitive row can be completed to a matrix in \(\mathrm{GL}_2(R)\), preserving all primitive pairs. Write the row as the first coordinate after that change. The fiber at \(r\) contains \(p^k\) pairs if \(r\) is a unit and \(p^k-p^{k-1}\) otherwise, out of \(p^{2k}-p^{2(k-1)}\) primitive pairs. This gives the first row of the table. At 3, an invertible diagonal rescaling changes \(\ell\) to the sum of coordinates while preserving each rail. Of the four off-axis pairs modulo 3, two sum to 0 and one to each of 1 and 2. The four axis pairs give two each to 1 and 2 and none to 0. Conditional on one such pair modulo 3, every compatible higher scalar digit vector has the same number of lifts by the primitive row. CRT makes the prime-power factors independent under the state uniform measure. Finally the Euclidean mass-vector contraction bounds every individual error by \(O(\rho^n)\), while a point of the target rail has stationary mass at least \(m^{-2}\); summing the pointwise relative bound over a fiber cannot increase it.

## Exact spectral and compression consequences

Use \(\widehat P(\xi)=\mathbb E[e^{2\pi i\xi r/p^k}]\). For a full primitive factor the only nontrivial coefficients occur at characters of conductor exactly \(p\), and they are all \(-1/(p^2-1)\). Indeed the likelihood differs from uniform by a constant plus a multiple of the indicator of \(p\mathbb Z/p^k\mathbb Z\); evaluating at a nontrivial mod-\(p\) character gives the stated coefficient. At 3 those nontrivial mod-3 coefficients are \(+1/4\) on the off-axis rail and \(-1/2\) on the axis rail, with no higher-conductor modes. The product formula then shows that all Fourier bias of the **stationary** scalar already factors through the squarefree kernel of \(m\).

Equivalently, writing \(U\) for uniform scalar mass and \(P\) for the stationary law,
\[
 1+\chi^2(P\|U)
 = \kappa_3\prod_{\substack{p\mid m\\p\ne3}}
          \left(1+\frac{1}{(p-1)(p+1)^2}\right),
\]
where \(\kappa_3=1,9/8,3/2\) for no ternary component, off-axis, or axis respectively. The first-row variance follows by weighing the squared deviations from 1 by \(1/p\) and \(1-1/p\); the product follows by independence. A mixture with weights \(2/3\) off-axis and \(1/3\) axis cancels the ternary bias exactly while leaving all other local factors unchanged. This is a mixture of conditioned ensembles, not a claim that a fixed seed and exact word length can switch rails. Conversely averaging over any choice of primitive completion row independent of the random full primitive pair cannot remove the nonternary bias: every such row has the same local law.

An exact fiber enumeration checked 7,689 bins in 93 combinations of modulus, rail and primitive completion, including mixed moduli and prime powers. The chi-square factorization was checked against the same distributions.

## Three archive transfers

- [Anti-Ramanujan spectral correction](https://github.com/eliottcassidy2000/math/commit/ccd8cfdbe056cb0d15d80043bd5d8fc8193c0ef1) separates a mixing mechanism from the sign of the measured deviation. Here the surviving Fourier spectrum is exactly a signed level-one prime spectrum rather than an expander-rate error.
- [Lonely-runner fiber shells](https://github.com/eliottcassidy2000/math/commit/2d88f0bc55cb48d256d7a42f230986526e69ecfe) motivate testing divisibility shells before deeper digits. In this problem the higher digits really are unbiased once the first shell is fixed.
- [Collatz parity versus sufficient likelihood readout](https://github.com/eliottcassidy2000/math/commit/cf79e01165757e868e0894e80d282af2e265b5f9) motivates asking which coarsening preserves the entire likelihood, not just a distance. The vector of divisibility bits is sufficient for distinguishing the stationary scalar law from uniform, and the explicit ternary mixture shows which bit can be debiased at its source.
