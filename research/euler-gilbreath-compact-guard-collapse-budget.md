# Compact guard banks have a logarithmic budget for modular collapse

The [compressed CRT lift](https://github.com/eliottcassidy2000/math/commit/f77aeaa07e4c1a9d2e09351cdd24448f60b5a636) forces most noncontrollers to collapse to a single residue at every designated prime. Its product-of-primes cost persists even if different primes collapse different sets of guards and no single guard carries all prescriptions.

Let a disjoint bank of \(R\) translated and dilated strict seven-site guards lie in span \(H\), with integer scales \(s_i>0\). For each prime \(p\), let \(\kappa_p\) be the fraction of guards whose **full marked union** collapses to just one residue modulo \(p\). Then
\[
 \sum_p\kappa_p\log p\;\le\;\log\!\left(\frac{H}{12R}\right).
\]
Indeed the fixed guard has marked offsets \(0,2,6,7,9,10,12\), whose differences have gcd one. Thus collapse is equivalent to \(p\mid s_i\), regardless of start. Summing the logarithms of the prime factors without multiplicity and then using concavity of \(\log\) gives
\[
 R\sum_p\kappa_p\log p
 \le \sum_i\log s_i
 \le R\log\!\left(R^{-1}\sum_i s_i\right).
\]
The physical spans are \(12s_i\); disjointness gives the claimed result. The same proof applies to the variable-shape patches if \(\kappa_p\) counts total collapse and \(s_i\) is replaced by the gcd of the differences of the distinct sites. For a patch with at least seven sites its span is at least six times this gcd.

Consequently in span \(H=O(R(\log R)^C)\), at most \(O_{C,\varepsilon}(\log\log R/\log\log\log R)\) designated primes can each collapse at least a fixed \(\varepsilon>0\) fraction of the guards. For \(N\) distinct primes, the logarithmic sum is at least \(\log(N!)\), which suffices for that inversion. Moreover, primes \(p\ge R^\alpha\) can have total collapsed fraction at most \(O_C(\log\log R/\log R)\) for fixed \(\alpha>0\). This is stronger than a bound on the largest single scale: rare giants cannot make many wheel constraints cheap for most guards.

This does **not** bound extraction loss for compact guard banks in general. It rules out reproducing a larger controller construction merely by distributing the same singleton-collapse constraints unevenly across scales. To move beyond this route at near-linear span, the ordinary residues should be supplied by guards that *remain spread across several residues* at most designated primes.
