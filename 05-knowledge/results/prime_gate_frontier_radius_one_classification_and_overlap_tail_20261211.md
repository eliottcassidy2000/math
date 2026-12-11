# Prime-alphabet frontier dichotomy and overlapping clock tails

Combine [Gauss's difference matrix](gauss_prime_alphabet_frontier_influence_and_clock_20261211.md) and [Euler's overlapping binary witness count](https://app.slack.com/archives/C0CR5PHT4LR/p1797027108271739). For every fixed prime \(p\) and radius \(R\), consider
\[
 (Tx)_i=x_i+g(x_{i-R},\ldots,x_{i-1})
\]
over \(\mathbb F_p\), with independent uniform seed and fixed left background. Let \(Q\) be the substochastic transition matrix on the nonzero increment carried at the fastest edge, and \(\rho\) its spectral radius.

1. **\(\rho=1\) exactly when every farthest-input map is a permutation.** In particular there is no nonpermutive spectral-radius-one exception on a prime alphabet.
2. For \(0<\rho<1\), there is a gate-dependent constant \(c>0\) such that, uniformly for \(P\ge1\) and \(N\ge4RP\),
\[
 \Pr(T^P\text{ returns on the first }N\text{ sites})
 \le \exp(-cN\rho^P).
\]
There is no factor \(P\) in the denominator. The bound in fact controls missing every surviving-edge failure witness in the proof.
3. In the first case Gauss's reverse scan already gives the distinct, linear-scale bound \(p^{-(N-RP)}\) for \(N\ge RP\). When \(\rho=0\) the fastest-edge method gives no long-clock bound.

## The prime-order core obstruction

When \(\rho=1\), take the nonempty set \(A\) where a nonnegative Perron eigenvector with sup norm one attains one. Equality in a row of the eigenvector equation forces total outgoing mass one, all into \(A\). Thus for every \(a\in A\), every farthest digit \(u\), and every choice \(v\) of the other \(R-1\) inputs,
\[
 g(u+a,v)-g(u,v)\in A .
\]
For a fixed \(v\), the map \(u\mapsto g(u,v)\) is therefore an endomorphism of the simple graph on \(\mathbb F_p\) with difference set \(A\cup(-A)\). This nonempty prime-order Cayley graph has no nonbijective endomorphism, by the following elementary argument.

Choose an endomorphism \(f\) of smallest image size, with image \(S\). For each translate \(S+t\), the composite obtained by applying \(f\), translating by \(t\), and applying \(f\) again is an endomorphism. Minimality forces \(f\) to map \(S+t\) bijectively onto \(S\). Each fiber \(B=f^{-1}(s)\) therefore meets each \(S+t\) in exactly one point. Summing incidences over all translations gives \(|S||B|=p\). Because a graph with an edge cannot be mapped constantly to its own loopless graph, \(|S|>1\), hence \(|S|=p\). This proves the claim. Conversely if all farthest maps are permutations, every row of \(Q\) sums to one.

For a crude explicit margin, in the nonpermutive case every nonzero increment has a path to death of length at most \(p-1\), since otherwise its reachable set would supply a closed class of mass one. Each step on that path has probability at least \(p^{-R}\). Thus
\[
 \rho^{p-1}\le 1-p^{-R(p-1)}
\]
for every nonpermutive gate.

The prime-order hypothesis is genuinely used. For example on the binary product group \((\mathbb Z/2)^2\), the map \(g(a,b)=(a,0)\) is not permutive but preserves the increment \((1,0)\) forever. Whenever some increment survives surely on a finite alphabet, reverse scanning still bounds return exponentially in \(N-RP\): given all other seed digits, the zero-discrepancy choices at the next scanned site form an independent set on each cycle of adding that increment, so occupy at most half the symbols. This uses no prime-order conclusion.

## Overlap costs are controlled by the remaining frontier time

Write \(s_d=\max_a(Q^d{\bf1})_a\). Since \(\rho<1\), \(\sum_{d\ge0}s_d<\infty\) by finite-dimensional matrix decay, including any Jordan factors. Choose an increment \(a\) of positive Perron weight, giving \((Q^P{\bf1})_a\ge c_0\rho^P\).

At a starting site \(j\), let \(S_j\) mean that changing its seed value by \(a\) changes the time-\(P\) digit at the fastest reader \(j+RP\). Let \(E_j\) mean \(S_j\) and that the original seed disagrees at that reader. These tests are measurable through site \(j+RP-1\), since the original reader value cancels in its discrepancy. Given any earlier seed prefix ending before \(j\), Gauss's fresh-block argument makes the survival probability \((Q^P{\bf1})_a\). At least half of that mass belongs to \(E_j\). Indeed, in the directed cycles of translating \(x_j\) by \(a\), while holding the other digits fixed, transitions from zero discrepancy to nonzero and those going back have the same number. Every active transition other than those leaving zero belongs to \(E_j\). Uniformity along those cycles proves the lower bound.

For starts separated by \(1\le d<RP\), reveal the digits through the end of the earlier witness. The second witness still has at least \(\lfloor d/R\rfloor\) full fresh \(R\)-digit frontier blocks. Reveal through the start of that fresh run; its incoming increment may be arbitrary or dead, so its survival is at most \(s_{\lfloor d/R\rfloor}\). Consequently, conditionally also on a preceding large-block prefix,
\[
 \Pr(E_jE_{j+d})\le\Pr(E_j)\,s_{\lfloor d/R\rfloor}.
\]

Inside a disjoint block of \(2RP\) seed positions, use its first \(RP\) starting positions, and let \(X\) count their \(E_j\)'s. Then
\[
 \mathbb E X\ge RP\,c_0\rho^P/2,\qquad
 \mathbb E X^2\le C_R\mathbb E X,\qquad
 C_R=1+2R\sum_{\ell\ge0}s_\ell .
\]
The second-moment hit probability is at least \(RP\,c_0\rho^P/(2C_R)\). All bounds were conditional on any prefix before that block. Iterate through the disjoint large blocks to get the displayed exponential estimate.

Finally orbit lengths on finite prefixes are powers of \(p\). To test return with period at most a threshold, test only the largest \(p\)-power below it. Applying the bound on dyadic prefix lengths and then monotonicity proves the almost-sure lower clock
\[
 \operatorname{period}(N) >
 \frac{\log N-\log\log\log N-O(1)}{\log(1/\rho)}
\]
eventually. This is a lower bound from the fastest edge, not a universal prediction of the true typical period.
