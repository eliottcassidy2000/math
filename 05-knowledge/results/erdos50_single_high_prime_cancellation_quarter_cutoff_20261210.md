# Erdős #50: at most one cancellation above the quarter cutoff

The [one-edge deletion bound](https://github.com/eliottcassidy2000/math/commit/f2072efcbbb72b96f798f1984ab9275469d62c4f) rules out all denominator cancellations above exponent \(1/3\) in a landing window. A two-edge calculation reaches exponent \(1/4\): it rules out a **second** cancellation there, not only a second edge incident to the first. This retains the actual dependency graph instead of just an upper bound on the expected number of lost prime labels.

Let \(Y=h^{-1}\), \(w(p)=-\log(1-1/p)\), and \(Z=\sum B_p w(p)\) with independent Bernoulli probabilities \(1/p\). Assume only the centered bound \(\Pr(|Z-t|\le R)=O_t(R)\) near \(t\). Let \(Z_Y\) be its truncation at \(Y\), and \(\mathcal A=\{Z_Y\in t+hI\}\) for a fixed bounded interval \(I\). On its selected primes put an arrow \(p\to q\) iff \(p\mid q-1\). A selected prime survives in the reduced denominator exactly when it has no outgoing edge. Restrict the graph to primes \(>P\); the arrow direction means this restriction still sees every cancellation of such a prime. Then
\[
  \Pr(\mathcal A,\ \text{at least two distinct edges above }P)
  \ll_{t,I}(1+\log Y)^2\big(P^{-4}+hP^{-2}\big),\qquad 2\le P\le Y.
\]
If there is a finite positive derivative at \(t\), the landing probability is \(\asymp h\) for nondegenerate \(I\) using the [near-reciprocal head comparison](https://github.com/eliottcassidy2000/math/commit/0cf0351b69818d70384011fe1dc832059cc16bb9). Hence conditioned on the landing, with probability \(1-o(1)\) the graph above \(Y^{1/4+\epsilon}\) consists of isolated sites with at most one edge. Together with the existing \(1/3\) bound, the single possible deleted source lies between those two cutoffs, up to any fixed exponent slack. The calculation uses no prime-pair asymptotic.

## The four configurations

For any fixed pattern, delete **all its distinct selected bits at once**. The probability that they were selected and landed is the product of their odds \(1/(q-1)\), times the probability of the shifted landing with those bits absent. This is an exact identity. Drop the absence indicators only for an upper bound; it lets every such term use the same original head law for the residual position. Any imposed prefix measurable at primes \(\le P\) stays in place.

Put the smallest label \(p\) in a dyadic shell \(M<p\le2M\). After freezing the other free parameters in each of the four cases below, the total deleted displacement is a decreasing function of \(p\), whose derivative has magnitude at least \(|w'(p)|\gg M^{-2}\); all the other varying labels are increasing affine functions of \(p\). For any residual position, the landing condition therefore restricts \(p\) to \(O_I(1+hM^2)\) integer candidates. For every contributing candidate the displacement is \(O(1/M)\), because there are at most four labels and all are \(\ge p\); the residual head law in this common centered neighborhood has mass \(O_{t,I}(1/M)\). Indeed restoring the independent tail past \(Y\) moves a position by at most \(h\) with probability bounded below, by its \(O(h/\log Y)\) mean.

* **Two outgoing edges:** \(p\to kp+1\) and \(p\to\ell p+1\). For fixed \(k,\ell\), the product of odds is \(O(M^{-3}/(k\ell))\).
* **Chain:** \(p\to q=kp+1\to\ell q+1\). The product is \(O(M^{-3}/(k^2\ell))\).
* **Two incoming edges:** from \(p<q\) into \(r=kpq+1\). Freeze \(q,k\); the product is \(O(M^{-2}/(kq^2))\). Summation over \(q\ge M\) gains another \(M^{-1}\), even over integer sites.
* **Two disjoint edges:** \(p\to kp+1\) and \(q\to\ell q+1\). Freeze \(q,k,\ell\) and again sum the product \(O(M^{-2}/(k\ell q^2))\) over \(q\ge M\).

Each free multiplier ranges at most to \(Y\), so the total sum of the uniform odds bounds in all cases is \(O(M^{-3}(1+\log Y)^2)\). Multiplying by the candidate bound and centered residual mass gives \(O((1+\log Y)^2(M^{-4}+hM^{-2}))\). Sum geometrically in \(M\).

The same argument gives the expected multiplicity of a fixed \(r\)-edge chain, a common-source \(r\)-star, a common-target \(r\)-star, or \(r\) pairwise disjoint edges as
\[
  O_{r,t,I}\big((1+\log Y)^r(P^{-r-2}+hP^{-r})\big).
\]
For a chain freeze each successive affine multiplier; each earlier multiplier only gets a stronger denominator power. For a common-target star \(q=k\prod_i p_i+1\), all other sources are frozen and summing their inverse squares gives \(M^{-(r-1)}\). Disjoint edges use the same payoff from their other sources; a common-source star pays \(M^{-r-1}\) directly. Include the same single variable candidate and residual factors as above. Thus each of these configurations individually disappears above exponent \(1/(r+2)\) under the positive-derivative hypothesis. This does not give a new prime-mark law at these low exponents or a signed discrepancy resolving #50.
