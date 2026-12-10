# Low-rank gate certificates for unbounded exponent-one rank in Erdős #25

2026-12-10. The [squarefull-kernel theorem](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation), brought back into the [research thread](https://app.slack.com/archives/C0CR5PHT4LR/p1796912905364469), already handles arbitrary singleton rules of bounded exponent-one rank. The [prefix-pruning argument](erdos25_unbounded_overlap_integrable_prefix_pruning_20261210.md) is an alternate approach there. Below is a different sufficient condition, with examples where exponent-one rank is unbounded and the sum of reciprocals of original moduli is infinite. This is not a general solution.

Use activated rules: a full congruence cylinder of modulus \(m\) may exclude an integer \(n\) only when \(n\ge m\). Write \(U\) for the full Haar union of the original cylinders. An activated gate is a congruence cylinder with its own modulus as activation time. Say it covers a rule if its modulus divides the rule modulus and the residue agrees.

**Saturated-gate criterion.** Suppose every original rule is covered by one from a countable family of gates with \(\Omega\) uniformly bounded, allowing several gate residues at a modulus, and almost every point of each gate lies in \(U\). Then the original activated set has natural density \(\mu(U)\).

In fact a version with errors holds. For every \(\epsilon>0\), it suffices to give bounded-\(\Omega\) gates whose union \(G\) has \(\mu(G\setminus U)\le\epsilon\), except that the remaining original rules may have activated upper density at most \(\epsilon\). The upper density of the original activated set is then at most \(\mu(U)+2\epsilon\). The bounded-\(\Omega\) comparison for the activated gate union is the [finite counting and approximation theorem allowing multiple residues](https://erdosproblems.ai/wiki/research/erdos_25/bounded_prime_rank). Divisibility is what makes the pointwise upper comparison respect activation. For the lower comparison, finite original prefixes are periodic up to finitely many initial points and their Haar masses increase to \(\mu(U)\). No assumption about the boundary of \(U\) is needed.

## An exact construction outside both fixed-rank and reciprocal-sum methods

Choose distinct primes \(p_j\) with \(\sum_j 1/p_j<\infty\), and reserve disjoint infinite reservoirs of other primes \(Q_j\) with \(\sum_{\ell\in Q_j}1/\ell=\infty\) for each \(j\). This is possible by first choosing the sparse \(p_j\)'s and then allocating finite successive blocks from the remaining divergent prime reciprocal series, with a block of mass at least one for each of the first \(s\) reservoirs at stage \(s\).

Choose arbitrary residues \(a_j\) modulo \(p_j\) and \(b_{j,\ell}\) modulo \(\ell\), and any sequence of positive thresholds \(r_j\to\infty\). For each \(j\), and every \(r_j\)-element subset \(S\) of \(Q_j\), use the single rule at modulus
\[
 m_{j,S}=p_j\prod_{\ell\in S}\ell
\]
whose residue imposes the anchor \(a_j\) and all \(b_{j,\ell}\) for \(\ell\in S\). These are distinct squarefree moduli with exponent-one ranks \(1+r_j\). On the anchor cylinder, the reservoir events are independent and their probabilities have divergent sum. Hence almost every point has infinitely many hits, in particular at least \(r_j\). This verifies saturation of the prime-modulus gates \([a_j]_{p_j}\). The avoidance density is exactly
\[
 \prod_j(1-1/p_j)>0.
\]
The original reciprocals diverge even within any single reservoir: fix \(r_j-1\) of its primes and let the last prime vary.

Also, the original full union \(U\) is dense in the profinite topology: a cylinder prescribes only finitely many prime coordinates, and some group \(j\) avoids all of them. Thus any finite clopen outer cover of \(U\) is the whole space, yet the Haar complement has the positive mass displayed above. The countable saturated gate union avoids that obstruction. One can include a non-saturated exceptional packet subfamily via the error version of the criterion.

## Archive draws

[Canonical star-seam coverage](https://github.com/eliottcassidy2000/math/commit/d4ed3e31) for certifying a whole family through reusable smaller pieces; [metagraph transport](https://github.com/eliottcassidy2000/math/commit/b9edc1fc) for requiring agreement on a projected coordinate rather than only a shared period; [the 15-of-16 Collatz gate](https://github.com/eliottcassidy2000/math/commit/2fda52b0) for distinguishing a gate's support statement from an occupation estimate.
