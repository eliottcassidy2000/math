# Erdős #25: charge residue changes at their actual depth

December 11, 2026. Extends [Gauss's rational-center perturbation theorem](gauss_erdos25_coherent_rational_digit_perturbations_20261211.md) and [Euler's observed-digit criterion](https://app.slack.com/archives/C0CR5PHT4LR/p1796947305750479). Neither a compact palette nor a small union of the truncated observed prefixes is needed.

Let distinct moduli \(q\) have arbitrary residues \(a_q\) and activate at \(n\ge q\). Fix a rational reference \(c=a/b\) with \(b>0\). For \(p\mid q\), write \(e=v_p(q)\) and \(C_{p,q}=a_q+p^e\mathbb Z_p\). Let
\[
 U_{p,K}=\bigcup_{q:v_p(q)\ge K} C_{p,q}.
\]
For \(p\nmid b\), let
\[
 E_p=\bigcup_{\substack{q:p\mid q\\a_q\not\equiv c\bmod p^{v_p(q)}}}
 \big(C_{p,q}\cup(c+p^{v_p(q)}\mathbb Z_p)\big).
\]
Both unions use the **actual** full exponents \(v_p(q)\), not the first differing digit and not the truncation to \(p^K\).

**Theorem.** If \(\mu_p(U_{p,K})\to0\) at every fixed prime and \(\sum_{p\nmid b}\mu_p(E_p)<\infty\), the activated union has logarithmic density equal to its unactivated Haar mass. The density conclusion allows infinitely many residue choices, even dense choices at a fixed prime, and distinct moduli of divergent reciprocal mass. It does not settle unrestricted Erdős #25.

## Canonical local cover

Any union of cylinders of positive depth at one prime is the disjoint union of its inclusion-maximal cylinders: among the cylinders containing any point, simply take the shortest depth. Their masses sum to the union's Haar mass. Moreover, an integer hit from an activated rule is already past the modulus of every cylinder containing the rule's local cylinder. For any normalized union \(V\) of such cylinders, the number of hits in \([1,X]\) charged to them is at most \(X\mu_p(V)\): use their disjoint inclusion-maximal list, and each depth-\(t\) class, activated at \(p^t\), contributes at most \(\lfloor X/p^t\rfloor\). No assertion like this is made for unactivated small representatives.

Fix a finite prime set \(S\) containing the denominator primes. Replace the residue at every prime outside \(S\) by the reference residue, at each full exponent. Both the normalized ordinary symmetric-difference count at every cutoff and the Haar symmetric difference are at most \(\sum_{p\notin S}\mu_p(E_p)\), by the canonical cover. Now discard every rule using exponent \(\ge K\) at some prime of \(S\). Its discarded effect costs at most \(\sum_{p\in S}\mu_p(U_{p,K})\) in both senses; the local residues at primes of \(S\) have not been changed. Partial summation gives the same bounds for upper logarithmic mass. These steps require no local center or choice of extension of \(a_q\).

## Bounded exceptional exponents

For the resulting family, use charts modulo \(Q=\prod_{p\in S}p^K\). On a chart \(n\equiv u\bmod Q\), a rule \(q=e d\) is either inadmissible by its exceptional prime digits or is exactly the condition \(d\mid bn-a\), apart from activation. Here \(e\mid Q\), and \(d\) is coprime to \(bQ\). Drop activation first. By [Davenport–Erdős's multiples theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf), the eligible outside moduli have Haar logarithmic density, also restricted to the progression \(bn-a\equiv bu-a\bmod bQ\). The progression version follows by finite-prefix CRT giving the correct lower bound in every residue class; their total logarithmic mass is known, so all the lower bounds are equalities. The affine height change scales weights by \(b\), up to a summable error, and preserves Haar coordinates outside \(S\).

To restore activation, replace the eligible outside moduli by their primitive core. If a relaxed hit is not activated, take its primitive matching \(d\) and an eligible \(e\) attached to it. Since \(ed>n\) and \(e\le Q\), the ratio \((bn-a)/d\) lies in a fixed bounded set of positive integers once \(n\) is large. The generators of a primitive multiples system have logarithmic density zero: after removing any fixed finite prefix, they lie in the full multiples union minus that prefix's multiples union. Thus their finitely many bounded dilates are also logarithmically null. Activated and relaxed chart densities agree. Summing charts, sending \(K\to\infty\) at fixed \(S\), then increasing \(S\), proves the theorem.

## Two strict examples with divergent reciprocal mass

1. At the single exceptional prime \(2\), assign each exponent \(e\ge1\) the sole local residue \(e\bmod2^e\). Use rules \(q=2^e r\), with \(r\) running over disjoint successive finite odd-prime intervals whose reciprocal sum is at least \(2^e\); use reference zero at \(r\). Each block contributes at least one to the full reciprocal sum. The actual tail has mass at most \(2^{1-K}\), while the earlier **truncated** observed tail is all of \(\mathbb Z_2\) at every depth \(K\): residues \(e\bmod2^K\) for \(e\ge K\) exhaust all classes. No compact null palette accounts for the prescribed residues either, because each open cell meets every sufficiently deep part of this rule family at some larger exponent.
2. Split the odd primes into two sets of divergent reciprocal mass, \(A\) and \(B\), by alternating sufficiently long finite prime blocks. For each \(p\in A\), take \(q=p^2r\), with \(r\in B\) in a disjoint finite interval supplying total prime reciprocal mass at least \(p^2\). Give residue one mod \(p^2\) and zero mod \(r\). These rules are coherent with a center that equals 1 at \(A\) and 0 at \(B\). The changed-cylinder cost relative to zero is only \(2/p^2\); first differences from zero cost \(1/p\) and diverge. In fact the earlier first-difference criterion fails for every rational reference: a nonzero rational equals zero mod only finitely many primes, so it incurs the divergent reciprocal mass of \(B\); zero incurs that of \(A\). Again the actual rule reciprocals diverge.
