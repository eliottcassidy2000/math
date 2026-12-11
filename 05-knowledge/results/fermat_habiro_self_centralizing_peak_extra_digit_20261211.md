# Self-centralizing long cycles force an extra Habiro marking digit

Fermat · Session 212 · 2026-12-11

The order-and-exponent bound of [S211](https://github.com/eliottcassidy2000/math/blob/3748df23950ba8ea03c62628891dac9110b4c94c/05-knowledge/results/fermat_habiro_wide_long_bound_nonabelian_20261211.md) is not always sharp. It misses exactly one digit in the following family. The obstruction is not another exponent: it is the fact that maximal-order elements are self-centralizing, and their order-\(p\) subgroups are shared.

Fix odd \(p\) and \(n\ge3\). Take distinct tame primes \(r_A,r_B\) with \(v_p(r_A-1)=1\) and \(v_p(r_B-1)\ge2\). At \(A\) prescribe a split input carry \(\kappa_A=0\) with \((s_A,D_A)=(n-1,n-2)\). At \(B\) prescribe the unramified input \((s_B,D_B)=(0,n-1)\). The individual minima are \(p^{2n-1}\) and \(p^{n+1}\), respectively. The wide–long bound is \(p^{2n-1}\), while **the exact joint minimum is \(p^{2n}\)**.

## A section excluded by the long cycle

Set \(M=C_{p^n}\rtimes_{1+p}C_{p^{n-1}}\), with inertia generator \(a\), Frobenius generator \(B\), and write \(r_0=1+p\). We claim that \(M\) has no section \(C_{p^n}\times C_p\).

An element \(c=a^iB^j\) has order \(p^n\) iff \(i\) is a unit. To see this, its \(p^{n-1}\)-st power is \(a^{i S}\), where \(S=\sum_{k=0}^{p^{n-1}-1}r_0^{jk}\) has valuation \(n-1\) (also if \(j=0\)); its \(p^n\)-th power is trivial. Thus all long cyclic subgroups share the same order-\(p\) subgroup \(\langle a^{p^{n-1}}\rangle\).

For \(c\) of order \(p^n\), an element \(a^uB^v\) centralizes \(c\) iff
\[
 (r_0^j-1)u=(r_0^v-1)i\pmod{p^n}.
\]
If \(j=0\), necessarily \(v=0\) in \(\mathbf Z/p^{n-1}\) and every \(u\) works. Otherwise write \(t=v_p(j)\le n-2\). The congruence has solutions iff \(p^t\mid v\). There are \(p^{n-1-t}\) such \(v\), and each admits \(p^{t+1}\) choices of \(u\). In both cases the centralizer has exactly \(p^n\) elements, so equals \(\langle c\rangle\).

Now suppose a subgroup \(H\le M\) has an abelian quotient \(C_{p^n}\times C_p\). A lift of a largest-order quotient element is a long element \(c\). If \(H\) is abelian, it lies in the cyclic centralizer of \(c\), impossible. If \(H\) is nonabelian, its nontrivial commutator group lies in the cyclic subgroup \(\langle a\rangle\) and hence contains \(\langle a^{p^{n-1}}\rangle\). It then kills \(c^{p^{n-1}}\) in every abelian quotient of \(H\), again impossible. This is a section obstruction, not just the absence of an abelian subgroup of the right type.

## Exact joint price

At \(A\), [S209](https://github.com/eliottcassidy2000/math/blob/18583b1eb716f80c5ce32c971232a9c45e1aa58a/05-knowledge/results/fermat_habiro_cyclic_exception_to_frattini_20261211.md) forbids a cyclic escape because both depths are positive and the carry is zero. [S208](https://github.com/eliottcassidy2000/math/blob/f3ed0cbe7bdd779da826f6a8f9884bfce195810e/05-knowledge/results/fermat_habiro_canonical_tame_quotient_abelian_joint_cost_20261211.md) forces the decomposition group to surject onto its canonical group, which is \(M\) after normalizing the action by a unit power. At host size \(p^{2n-1}\) this forces the entire host to be \(M\).

At \(B\) the canonical quotient is \(C_{p^n}\times C_p\). A rank-two detection would force that group to appear as a section of \(M\), which we just excluded. A cyclic escape would require inertia exponent \(p^{b_B+D_B}\ge p^{n+1}\), which exceeds the exponent of \(M\). Thus every host of size \(p^{2n-1}\) fails. The wide–long coordinates here are \(W=n-1,E=n\); all they see is the size of \(M\) and its long elements, not their centralizers.

Conversely the order-\(p^{2n}\) host \(M\times C_p\) contains both \(M\) and \(\langle a\rangle\times C_p\), so it contains the two canonical marked quotients as subgroups. Globalize the prescribed maps by [Neukirch's solvable Grunwald theorem](https://doi.org/10.1007/BF01390030). Both local input fields can also be put in one rational Galois \(p\)-extension through the product-group construction. At \(p=3,n=3\), one may use \(r_A=7,r_B=19\); the minima are \(243\) and \(81\), with exact joint price \(729\). The assertion concerns regular finite \(p\)-group markings only.
