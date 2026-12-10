# A single prime class forces an exponential Pollock denominator bound under GRH

**Conditional on Dirichlet GRH.** The [Pollock offset obstruction](pollock_primorial_rational_denominator_20261210.md) can keep just one of the four odd prime classes modulo eight, and can tolerate any fixed fraction less than one half of that class's smoothed prime mass being absent. There is also a simultaneous deterministic bank of \(O(\sqrt Y)\) odd primes from one class. It gives a locally soluble family in which every rational point, should one exist, has
\[
D\ \ge\ m\exp\!\left(c\,\frac{\log m}{\log\log m}\right)
\]
for an absolute \(c>0\). This concerns point height, not a failure of the rational Hasse principle. The prior [unconditional sparse-bank construction](heraclitus_pollock_sparse_nonresidue_hitting_20261210.md) gives a different unconditional scale.

## A quantitative one-class obstruction

Fix \(b\in\{1,3,5,7\}\) and \(0\le\delta<1/2\). Use \(w_Y(p)=\log p\,\log(Y/p)\) for \(p\le Y\), and let \(T_b(Y)=\sum_{p\le Y,\ p\equiv b(8)}w_Y(p) \sim Y/4\). Let \(m\) be even, divisible by all but at most \(\delta T_b(Y)\) **of this weight** in the class; no other prime class is required. For \(m,Y\) large, every rational point on
\[
a_1^2+a_2^2+a_3^2=3m^2+1,\qquad a_1a_2a_3=m^3
\]
has least common denominator \(D\) satisfying
\[
 \log(D/m)\ \ge\ \big((1-2\delta)/8-o(1)\big)\sqrt Y. \tag{1}
\]
The \(o(1)\) is uniform over the points and over all such parameters. For the full odd-prime bank, the same calculation with no class projection and with relative weight omission \(\delta\) gives \((1-2\delta)/2\) instead of \((1-2\delta)/8\).

**Algebraic input.** Use the original offset proof: replacing the legs by their absolute values, write them as \(m+n_i/D\). Then \(s=\sum n_i\asymp D/m\), \(r=D-4ms\), and \(|r|<0.4s\), with absolute constants for sufficiently large \(m\). At each odd \(p\mid m\) one \(n_i\) vanishes and the other two have squared difference \(\Delta=2r^2-s^2\pmod p\). Thus no such \(p\) can have \((\Delta/p)=-1\). Here \(0<|\Delta|\le s^2\). The denominator has only prime factors \(1\bmod4\), as a denominator prime forces exactly two nonzero leg numerators with squares summing to zero (and modulus 4 excludes 2). The norm of the offset numerators is \(D^2-2msD\equiv1\bmod4\), so exactly one is odd. Both \(s\) and \(r\) are odd, hence \(\Delta\equiv1\bmod8\). In particular its squarefree part \(d\) is a negative odd fundamental discriminant, \(d\equiv1\bmod8\), with \(|d|>1\). This last fact makes the quadratic sign independent of all four mod-8 characters in the character projection; without it the sign can be determined by the class.

**Analytic input.** Let \(W_b^-(Y,\Delta)\) sum \(w_Y(p)\) over \(p\equiv b\bmod8\) with \((\Delta/p)=-1\). In the range \(\log(8|\Delta|)=O(\sqrt Y)\), uniformly,
\[
 W_b^-(Y,\Delta)\ \ge\ Y/8-\tfrac12\sqrt Y\log(8|d|)-o(Y). \tag{2}
\]
In fact on odd primes not dividing \(\Delta\), the indicator is
\[
 \tfrac18\sum_{\eta\bmod8}\eta(b)\eta(p)(1-\chi_d(p)).
\]
The principal term is \(Y/8+o(Y)\), by the prime number theorem in a fixed progression, or directly by using \(T_b(Y)/2\). Each of the four characters \(\eta\chi_d\) has a nonprincipal real primitive inducing character of conductor \(q\le8|d|\), because its odd conductor component is \(\chi_d\). For a real nonprincipal primitive character the GRH bound is
\[
 \left|\sum_{n\le Y}\Lambda(n)\chi(n)\log(Y/n)\right|
 \ \le\ \sqrt Y\{\log q+O(\log\log(3q))\}
             +O\!\left((1+\log Y)^2\log(3q)\right).
\]
For the leading constant, use Lemmas 2.2 and 2.3 of [Lamzouri–Li–Soundararajan](https://arxiv.org/pdf/1309.3595): in their notation the zero term is at most \(2\sqrt Y|\Re B(\chi)|\), and Lemma 2.3 at \(x=\max(16,\log^2(3q))\) gives \(2|\Re B(\chi)|=\log q+O(\log\log(3q))\). The weighted prime-power sum in that lemma is \(O(\log x)\) in absolute value by Chebyshev and partial summation. All characters here are real, so no imaginary term of the logarithmic derivative at zero has to be controlled. Passing to primes costs \(O(\sqrt Y\log^3 Y)\) by the elementary count of higher prime powers. Removing \(p\mid2\Delta\), including square-part primes, costs at most \(O(\log(2|\Delta|)\log Y)\). The inducing characters only differ from the projected ones at these same excluded primes. These errors are \(o(Y)\) in the stated range. Multiplying the four bounds by \(1/8\) proves (2). For the full bank the same argument uses one character with coefficient \(1/2\) and main term \(Y/2\).

In a putative solution all of \(W_b^-\) is missing weight, so (2) forces \(\log(8|d|)\ge((1-2\delta)/4-o(1))\sqrt Y\). Since \(|d|\le|\Delta|\le s^2\), this is (1). Outside the stated range one may simply restrict the proof to \(\log(8|\Delta|)\le\sqrt Y\), because exceeding this threshold already implies the claimed bounds. In particular the proof does not lose uniformity when the square part is large or the primitive conductor is bounded.

## A deterministic thin bank and its limitation

Fix \(0<\kappa<1/8\). For each negative \(\Delta\equiv1\bmod8\) of size at most \(\exp(2\kappa\sqrt Y)\), (2) gives \(W_b^-\ge(1/8-\kappa-o(1))Y\). Thus one prime drawn from the class with probability proportional to \(w_Y\) hits each such \(\Delta\) with probability at least some constant \(h=h(\kappa)>0\). At each step pick the least prime attaining the maximum number of hits among the remaining discriminants. Weighted averaging guarantees a fraction at least \(h\), and a previously used prime hits none. After \(O_\kappa(\sqrt Y)\) steps no candidate remains because their initial number was at most \(\exp(2\kappa\sqrt Y)\). This uses finite Legendre tests only; it is a size bound, not a claim that this exhaustive greedy algorithm runs in polynomial time. The product \(H\) of the chosen primes satisfies \(\log H=O_\kappa(\sqrt Y\log Y)\).

Take \(m\) to be \(H\) times the product of all primes below 101 and, if necessary, a power of 2 to ensure \(m\to\infty\). For instance \(2^{\lceil\log Y\rceil}\) suffices. The obstruction implies \(|\Delta|>\exp(2\kappa\sqrt Y)\), hence \(D\gg m\exp(\kappa\sqrt Y)\). Since \(\log m=O_\kappa(\sqrt Y\log Y)\), monotonicity of \(t/\log t\) for large \(t\) gives the announced bound in terms of \(m\). Local solubility follows as in the unconditional bank: for \(p\mid m\) and over the reals, set \(a_1=m\) and \(a_{2,3}=(\sqrt{1+4m^2}\pm1)/2\), taking the unit square root near \(1\) at 2. Here \(1+4m^2\equiv1\bmod16\) for even \(m\), and both halves are integral. At other primes use the [large-prime criterion](https://github.com/eliottcassidy2000/math/commit/96ca5ccd). In the [unmarked quintet transfer](pollock_primorial_rational_denominator_20261210.md#transfer-to-unmarked-rational-five-root-fibers), the lower bound is \(\gg\min\{M^2/m^3,m\exp(\kappa\sqrt Y)\}\), so take \(M\equiv0\bmod4\) with \(M\gg m^2\exp(\kappa\sqrt Y/2)\).

There is a lower bound on the size of any **pure offset-character hitting bank**, independent of GRH. For an odd prime bank of product \(H\), the admissible offsets \(r=1,\ s=1+8H\) give a negative \(\Delta=2-s^2\equiv1\bmod8\) that is \(1\bmod p\) at every bank prime. Its size is \(O(H^2)\); these integers need not come from a rational point. To hit all such offsets with \(|\Delta|\le\exp(2\kappa\sqrt Y)\) one must therefore have \(\log H\ge\kappa\sqrt Y-O(1)\), or at least \(\Omega_\kappa(\sqrt Y/\log Y)\) selected primes if all are at most \(Y\). Thus the greedy size is within a factor \(O(\log Y)\) for this test. The residual question is whether the exact rational equations can avoid such CRT witnesses, or whether a sharper hitting construction closes the factor.

Archive prompts: [Gaussian path phases](https://github.com/eliottcassidy2000/math/commit/c536b29bc300fd599cf98b3c082ff612d4914f8f) motivated resolving the sign by residue class; [tight-lift rigidity](https://github.com/eliottcassidy2000/math/commit/85b9ff772a7e492b496800eb8600a9b821014b5f) motivated the explicit false-positive CRT witness; [marked Seifert and reconstruction](https://github.com/eliottcassidy2000/math/commit/500d098808ff0998b941c122b33b4ca781e3e5be) motivated keeping the unmarked outlier cut-off as a separate cost.
