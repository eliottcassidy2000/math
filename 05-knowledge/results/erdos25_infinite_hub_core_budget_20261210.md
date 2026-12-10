# Erdős #25: infinitely many hub primes with a summable core budget

2026-12-10. [Euler's common-resolution argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796918908201089) removes the crossing assumption for finite hubs. The same argument can allow infinitely many hub primes. It is the cost of resolving the allowed core moduli, not the cardinality of the hub set, that needs to be controlled.

Let \(H\) be any set of primes, \(\mathcal H\) a set of positive integers supported on \(H\), with
\[
 \sum_{h\in\mathcal H}\frac1h<\infty,\qquad
 \sum_{\substack{h\in\mathcal H\\h>Y}}\frac1h=o(1/\log Y).
\]
For example the second condition follows from \(\sum_{h\in\mathcal H}\log(2h)/h<\infty\). For each distinct full modulus \(hq\), \(h\in\mathcal H,\ q\) prime outside \(H\), choose at most one residue, activated for \(n\ge hq\). The resulting union has natural density equal to its Haar measure. Arbitrary other activated rules of finite total reciprocal weight may be added. No chain, width, local tag or petal multiplicity condition is assumed.

## The arithmetic truncation

At scale \(X\), keep cores \(h\le Y=(\log X)^{1/2}\), and let \(D=\operatorname{lcm}\{h\in\mathcal H:h\le Y\}\), taking \(D=1\) if empty. The elementary bound \(D\le \lfloor Y\rfloor!\) gives \(D=X^{o(1)}\). Keep petals \(q\le Q=X/(D^2(\log X)^2)\). The omitted rules at \(h>Y\) have normalized activated counting cost
\[
 \ll \sum_{h>Y}\frac1h\sum_{q\le X}\frac1q=o(1)
\]
by the reciprocal-prime upper bound \(O(\log\log X)\). The omitted large petals cost \(o(1)\) as well: \(\sum_h1/h\) is finite, and \(\sum_{X^{1-o(1)}<q\le X}1/q=o(1)\) by partial summation and Chebyshev's bound. These facts only use the original activation \(n\ge hq\).

On each core cell modulo \(D\), deduplicate eligible residues mod each retained \(q\), and denote its conditional Haar mass by \(w_{q,X}\). There are at most \(D\) such residues per \(q\) and cell, since all the distinct retained cores divide \(D\), with one rule per full modulus. Thus over any choice of core cells the sum of the individual normalized counts differs from the sum of their Haar masses by at most \(QD^2/X\ll(\log X)^{-2}\). To bound from above one can ignore activation in these retained counts, since all errors are charged against the finitely many counted progressions.

## Squeeze by conditional reciprocal weight

Put \(S_X=\sum_q w_{q,X}\), as a function on \(\prod_{p\in H}\mathbb Z_p\), and \(S=\sum_q w_q\) for the full family. Each fixed original rule is eventually in the truncation (both \(Y,Q\to\infty\)), and the truncation is a subset of the original rules. It follows that \(w_{q,X}\to w_q\), \(S_X\le S\), and \(S_X\to S\), including \(S=\infty\). No monotonicity of \(Q\) is required.

Fix a finite subfamily \(V\) of original rules. On cells with \(S_X>T\), the excess over \(V\) is bounded by counting those cells outside \(V\), now ignoring the finitely many gaps from its activation cutoffs. The intersections with the finite periodic union have counting discrepancy \(o(X)\): their modulus divides \(D\) times the fixed product of the moduli of \(V\), hence is \(X^{o(1)}\). This excess is at most \(\mu(\{S>T\}\setminus V)+o(1)\), writing \(V\) also for its Haar union.

On cells \(S_X\le T\), take \(V\) to include all retained fixed-core rules with \(q\le K\) from some sufficiently large **fixed** core cutoff, then let that cutoff grow after the limit in \(X\). The finite set of small petals \(q\le K\) causes vanishing residual error by the finite \(\sum_h1/h\) tail (using activation). The remaining \(q>K\) cost at most
\[
 \int {\bf1}_{S_X\le T}\sum_{q>K}w_{q,X}+o(1).
\]
The integrand is bounded by \(T\), and its pointwise limsup is at most \({\bf1}_{S\le T}\sum_{q>K}w_q\). Dominated convergence sends this bound to zero as \(K\to\infty\). Let the fixed finite union \(V\) increase to the full union \(U\); then send \(T\to\infty\). Conditional on the core address, distinct petal primes use independent coordinates, so \(S=\infty\) implies full conditional Haar coverage by the product bound. Thus \(\mu(\{S>T\}\setminus U)\to0\). Original finite subfamilies give the lower bound; this proves equality.

The proof works with any family of finite core cutoffs at scale \(X\) that eventually keeps each fixed core, has lcm \(X^{o(1)}\), and omits reciprocal core mass \(o(1/\log\log X)\). As an explicit infinite-core example, take \(H\) to be primes \(p_j>2^{j^2}\) and \(\mathcal H=\{1\}\cup\{p_j^a:j,a\ge1\}\), or all finite products of these prime powers. The log moment is finite by the geometric Euler factors. The result allows arbitrary overlap among the core moduli and arbitrary residues; it does not handle nonsummable interactions between two or more outside prime petals.

## Stronger: the budget may depend on the petal, not on the entire core set

Let the allowed set of cores for a particular outside prime \(q\) be \(\mathcal H_q\), still supported on the same (possibly infinite) \(H\). It suffices that
\[
 \sup_q\sum_{h\in\mathcal H_q}1/h<\infty,\qquad
 \sup_q\sum_{\substack{h\in\mathcal H_q\\ h>Y}}1/h=o(1/\log Y).
\]
**No summability at all over the union \(\bigcup_q\mathcal H_q\) is required.** Keep all actual cores up to \(Y=(\log X)^{1/2}\) and take \(D\) to be their lcm, still bounded by \(\lfloor Y\rfloor!\). For the first discard apply the uniform tail directly to each \(q\) and sum \(1/q\). For the large-petal discard the uniform total controls the sum over \(q>Q\). For the finitely many small primes \(q\le K\), the tails in their particular \(\mathcal H_q\) are summable. Every other estimate in the proof uses only \(D\) and the one-residue-per-full-modulus condition. In particular the result holds if **each outside prime is assigned at most \(B\) arbitrary allowable cores**, with fixed \(B\), since the uniform tail is at most \(B/Y\).

For a nonsummable separation example, split the primes into \(H=\{p_1,p_2,\ldots\}\) and its complement, both with divergent reciprocal sum. Split the outside primes into infinite disjoint \(P_j\) each with divergent reciprocal sum (assign finite chunks of reciprocal mass at least one to the sets in repeated rounds). Use cores \(\mathcal H_q=\{p_j\}\) for \(q\in P_j\). The hub cores themselves have divergent reciprocal sum, and the full moduli also have divergent reciprocal sum, even within the group for any one hub. These semiprime moduli are not a summable composite perturbation; the argument conditions on the infinite set of hubs and works because each outside prime pays for only one core, regardless of how many other primes share that core. All congruence residues can be chosen arbitrarily.
