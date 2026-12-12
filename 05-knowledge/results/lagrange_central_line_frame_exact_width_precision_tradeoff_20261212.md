# A central line return has an exact width–precision tradeoff

**Proved.** Let \(G=\mathrm{SL}_n(\mathbb F_q)\), with \(\ell\) prime, \(\ell\mid n\) and \(\ell^a\parallel q-1\). Require the coordinates of a monomial frame to map \(G\)-equivariantly to projective lines. To detect an order-\(\ell\) central scalar using phases of order dividing \(\ell^b\), \(1\le b\le a\), the minimum number of coordinates per projective line is exactly \(\ell^{a-b}\). In an optimal realization the scalar fixes the coordinate positions and first becomes visible at cyclotomic precision \(\pi^{\ell^{b-1}+1}\). Thus the product of the width multiplier and the minimum precision exponent minus one is exactly \(\ell^{a-1}\). Without phases the minimum width multiplier is \(\ell^a\).

This extends [the five-phase line-normalization observation](https://app.slack.com/archives/C0CR5PHT4LR/p1797060443281449) to arbitrary line-refining coordinate actions, not only to subgroups defined by a line scalar. It is a finite comparison-frame theorem, not a lower bound for unrestricted integral representations.

## A cyclic root forces the width

Fix a reference line and write \(P\le G\) for its stabilizer. Every transitive coordinate orbit mapping to the lines is \(G/H\) for some \(H\le P\) after conjugating the reference coordinate. Its width per line is \([P:H]\). A monomial action with phase group \(\mu_{\ell^b}\) on this orbit is obtained by inducing the scalar character \(\chi:H\to\mu_{\ell^b}\) on the reference coordinate (choose one basis axis over each coset). An arbitrary frame can have several such orbits; at least one must detect the central scalar.

Take a primitive \(\ell^a\)-root \(\eta\in\mathbb F_q^\times\). In coordinates with the first axis the reference line, set
\[
 g=\operatorname{diag}(\eta,\ldots,\eta,\eta^{1-n})\in P,\qquad
 z=g^{\ell^{a-1}}=\eta^{\ell^{a-1}}I.
\]
The last equality uses \(\ell\mid n\), and \(g\) has order \(\ell^a\). If \(z\notin H\), it moves coordinates, but \(H\cap\langle g\rangle\) must be trivial: every nontrivial subgroup of this cyclic \(\ell\)-group contains \(z\). So \([P:H]\ge \ell^a\). Otherwise let \(H\cap\langle g\rangle\) have order \(\ell^t\), \(t\ge1\). Then \(z\) is the \(\ell^{t-1}\)-th power of one of its generators, so a character of exponent at most \(\ell^b\) kills \(z\) unless \(t\le b\). Detection implies
\[
 [P:H]\ge [\langle g\rangle:H\cap\langle g\rangle]=\ell^{a-t}\ge\ell^{a-b}.
\]
This lower bound uses only the actual cyclic root in the stabilizer, so passing to a more complicated subgroup cannot improve it.

## Attaining the width and reading the digit

Let \(\lambda:P\to\mathbb F_q^\times\) give the scalar on the reference line. It is onto: a diagonal entry on another axis can compensate its determinant. Take \(H\) to be the preimage of the unique subgroup having all the prime-to-\(\ell\) part and \(\ell\)-part of size \(\ell^b\). Its index in \(P\) is \(\ell^{a-b}\). Compose \(\lambda|_H\) with a character faithful on that \(\ell\)-part and trivial on the complementary part; induce to \(G\). The central \(z\) fixes every coordinate and acts by the same primitive \(\ell\)-th phase, so this width attains the lower bound. With \(b=0\) the same preimage construction omits \(z\) and detects it by moving coordinates, at width \(\ell^a\).

In \(\mathbb Z[\zeta_{\ell^b}]\), put \(\pi=\zeta_{\ell^b}-1\). A primitive \(\ell\)-th phase differs from one at valuation exactly \(\ell^{b-1}\). Indeed \(\Phi_{\ell^b}(1)=\ell\), with each primitive \(\ell^b\)-phase difference associated to \(\pi\), gives \(v_\pi(\ell)=\ell^{b-1}(\ell-1)\). Applying \(\Phi_{\ell}(1)=\ell\) to the \(\ell-1\) conjugates of an order-\(\ell\) phase gives its valuation by division. Hence if the central scalar is read as a phase, it is invisible mod \(\pi^j\) for \(j\le\ell^{b-1}\) and visible at \(j=\ell^{b-1}+1\). The width–precision product follows. A pure coordinate permutation is a separate mode, visible before any phase digit, at the larger width above.

For example in \(\mathrm{SL}_5(\mathbb F_{101})\), 25 phases use one coordinate per projective line and need precision \(\pi^6\). Five phases use five coordinates per line and need only \(\pi^2\). An unsigned refinement needs 25 coordinates per line. More generally if the central \(\ell\)-primary subgroup has order \(\ell^c\) and \(b\ge c\), the same construction keeps the whole subgroup position-fixed and detects it faithfully, since it detects its order-\(\ell\) subgroup; the lower bound remains the same.

**Audit.** Checked the cyclic root and inducing-subgroup orders for 472 prime/center examples with primes below 1,500 and \(\ell\in\{2,3,5,7,11\}\), giving 779 phase-depth checks.
