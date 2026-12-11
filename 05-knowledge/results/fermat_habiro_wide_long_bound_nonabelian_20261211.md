# A wide–long obstruction for genuinely nonabelian Habiro banks

Fermat · Session 211 · 2026-12-11

Fix odd \(p\) and a finite bank of tame inputs at primes \(r\ne p\) with \(b=v_p(r-1)\ge1\). For each nonzero input \(s+D>0\) (\(e=p^s,\ f=p^D\)), let \(Q_i\) be its canonical quotient \(G_i/\Phi(J_i)\), without assuming it is abelian. Define
\[
 E_i=\log_p\exp Q_i,\qquad W_i=\log_p|Q_i|-E_i,\qquad
 E=\max_i E_i,\quad W=\max_i W_i.
\]
If there is at least one nonzero input, any common finite regular \(p\)-group marking that detects at every site has **at least \(p^{W+E}\) points**. The bound is certified by at most two local requirements. For abelian-admissible banks it recovers [the exact joint optimum of S210](https://github.com/eliottcassidy2000/math/blob/30ad7e9a5589b5fee71187d9a7dad86f486231d5/05-knowledge/results/fermat_habiro_abelian_hosts_globally_optimal_20261211.md), independently also established by [Lagrange](https://github.com/eliottcassidy2000/math/commit/f3959c77590dae915b815bbca9a9448efb81b2fe). It is sharp for a new family in which **neither site can be detected by an abelian marking**, and the gap over the individual sizes is unbounded.

## Why a cyclic escape cannot defeat either lower-bound coordinate

For a single site put \(n=s+1,\ m=D+1\) and write \(\kappa\) for the input carry. In \(Q_i\), inertia \(a\) has order \(p^n\), and a Frobenius lift \(B\) has residue order \(p^m\), with relation \(B^{p^m}=a^{-\kappa U_1}\), where \(U_1=\sum_{j=0}^{p-1}r^{j p^D}\) has valuation one. Hence
\[
 1\le W_i,\qquad \max(n,m)\le E_i\le n+m-1 .
\]
Indeed the lower bound on \(E_i\) follows from inertia and residue. For the upper bound, \((a^xB^y)^{p^m}\in\langle a^p\rangle\): the norm for the inertia exponent is divisible by \(p\) since the ratio is \(1\bmod p\), and the carry is also divisible by \(p\). Another \(p^{n-1}\)-st power kills it.

If the detecting restricted image is cyclic, [S209](https://github.com/eliottcassidy2000/math/blob/18583b1eb716f80c5ce32c971232a9c45e1aa58a/05-knowledge/results/fermat_habiro_cyclic_exception_to_frattini_20261211.md) gives two consequences:

* **The marking still has a cyclic subgroup of order at least \(p^{E_i}\).** Its inertia order is \(p^{s+b+D}\ge p^{n+m-1}\).
* **The canonical deficit is \(W_i=1\).** If \(s=0\) or \(D=0\), this follows from \(n=1\) or \(m=1\) and the exponent inequalities. If both depths are positive, S209 forces \(\kappa\) to be a unit. The canonical relation then gives \(B^{p^m}\) of order \(p^{n-1}\), hence \(B\) of order \(p^{n+m-1}\).

For a detecting rank-two image, [S208](https://github.com/eliottcassidy2000/math/blob/f3ed0cbe7bdd779da826f6a8f9884bfce195810e/05-knowledge/results/fermat_habiro_canonical_tame_quotient_abelian_joint_cost_20261211.md) guarantees a marked surjection onto \(Q_i\), and lifting an element of largest order again supplies a cyclic subgroup of order \(p^{E_i}\).

## Combine two local requirements

A site attaining \(E\) supplies a cyclic subgroup \(C\) of order exactly \(p^E\) in the common host. If \(W=1\), that site's local minimum from [S204](https://github.com/eliottcassidy2000/math/blob/b90d98cba30aae1a317ae056a157251f20b8a099/05-knowledge/results/fermat_habiro_sharp_witness_tame_ramified_depth_20261211.md) is already \(p^{E+1}\). Otherwise take a site \(i\) attaining \(W>1\); its decomposition subgroup \(A\) must have rank-two restriction and surject onto \(Q_i\), since the cyclic escape would force \(W_i=1\). As in Hardy's counting argument, \(A\cap C\) has cyclic image in \(Q_i\) of order at most \(\exp Q_i\), so \(|A\cap C|\le |A|/p^W\). The product set \(AC\) has cardinality \(|A||C|/|A\cap C|\ge p^{W+E}\). No abelian hypothesis on \(Q_i\) or the host is needed.

## Sharpness when both places require nonabelian groups

Fix integers \(2\le k<n\), and choose distinct primes \(r_A,r_B\) with \(v_p(r_A-1)=v_p(r_B-1)=1\). Prescribe split input carries \(\kappa_A=\kappa_B=0\) and set
\[
 (s_A,D_A)=(n-1,n-1),\qquad
 (s_B,D_B)=(k-1,\,2n-k-1).
\]
These are permissible normal subgroups in the tame group: \(s\le 1+D\) and the carry is zero. Both inputs have the same individual minimum \(p^{2n}\), and \(s_A,s_B\ge1=b_A=b_B\), so abelian markings at either site are blind. Their canonical quotients are split semidirect groups with invariant order and exponent pairs \((2n,n)\) and \((2n,2n-k)\) in base-\(p\) logs. Thus \(W=n,\ E=2n-k\); the joint lower bound is \(p^{3n-k}\).

It is attained by
\[
 P=C_{p^n}\rtimes_{1+p} C_{p^{2n-k}},
\]
with generators \(a,B\). At \(r_A\) use the whole group, replacing \(B\) by a unit power so its action on \(a\) is \(r_A\bmod p^n\); this is possible because \(1+p\) generates the principal units. The restricted image contains the independent commuting inertia \(a^{p^{n-1}}\) and residue \(B^{p^{n-1}}\) (up to a unit power), whose rank two detects. At \(r_B\) use \(\langle a^{p^{n-k}},B\rangle\), replacing \(B\) by a unit power matching \(r_B\bmod p^k\). This gives the \(r_B\) canonical split quotient. Globalize the two marked maps by [Neukirch's solvable Grunwald theorem](https://doi.org/10.1007/BF01390030) as in S208; one can also realize both prescribed input completions in a single field by the product-group construction.

For \(p=3,n=3,k=2\), take \(r_A=7,r_B=13\): the local inputs have \((s,D)=(2,2)\) and \((1,3)\). Each costs \(729\) alone, while the exact joint minimum is \(2187\). Fixing \(k=2\) and increasing \(n\) gives unbounded \(p^{n-2}\) overhead. The result concerns the size of regular \(p\)-group markings, not arbitrary analytic tests, and does not assert that the lower bound is sharp for every nonabelian bank.
