# The cubic Hecke label survives the original dyadic CM host

**Proved:** the cubic norm character can be read by a standard local determinant twist at the precise prime progression used by a compatible dyadic host. Its label does not disappear by residue-degree powering. The corresponding positive progression-restricted prime ramp still detects every hypothetical off-line zero of the cubic standard factor, with an \(O(\sqrt X)\) correction for all higher prime powers after exact centering. No upper bound on that ramp is proved.

This is a continuation of [CM-HOST-SELECTOR](CM-HOST-SELECTOR.md), not a contradiction of its no-go: the new local character is **extra Hecke coefficient data**, not a function of the finite CM embedding label. The [elliptic theta block](ELLIPTIC-THETA-BLOCK.md) is an independent, geometric realization of that additional data at degree three. The actual dyadic parameter and place condition are in [PrimeSums.lean](https://raw.githubusercontent.com/lsernau/grh-lean/main/grh/src/New/Reduction/PrimeSums.lean); no source verification claims are needed beyond that design.

## 1. One compatible progression and one exact local calculation

Fix \(q_0=48\), \(d\) prime with \(d\equiv23\bmod48\), and \(q_1=48\cdot2^t\). This meets the split-at-2 and split-at-3 residue conditions for the usual auxiliary quadratic character \(\chi_d\) and \(q_0\mid2(d+1)\), \(q_0\nmid d+1\). Put \(K_d=\mathbf Q(\sqrt{-d})\), \(F=\mathbf Q(\sqrt{-3})\), \(E=K_d(\zeta_{q_1})\), and \(E^+=E^{c=1}\). The imaginary quadratic \(F\) is already in the cyclotomic factor. The two factors of \(E/\mathbf Q\) are linearly disjoint, since the ramification at \(d\) occurs in the first alone.

At a good rational \(p\equiv1\bmod48\) with \(\chi_d(p)=-1\), the Frobenius in
\(\operatorname{Gal}(E/\mathbf Q)=C_2\times(\mathbf Z/q_1)^\times\)
is \((-1,p)\), while complex conjugation is \((-1,-1)\). The decomposition group cannot contain \(c\): its cyclotomic component has image \(1\) modulo 48. Hence **the local quadratic pair \(E/E^+\) is split** even though \(p\) is inert in \(K_d\). Both residue degrees of the marked places of \(E\), over \(p\) or over the corresponding degree-one prime \(\mathfrak p\) of \(F\), are a power of two: the order of \(p\bmod q_1\) divides the order \(2^t\) of the kernel of reduction to \(q_0\), and the least common multiple with 2 is still such a power.

Let \(\psi\) be the nontrivial cubic character of \(N/F\), and form \(\psi_E=\psi\circ N_{E/F}\) on ideles. At a good place \(w\) over \(\mathfrak p\), 
\[
 \psi_E(\varpi_w)=\psi(\mathrm{Frob}_{\mathfrak p})^{f(w/\mathfrak p)} .
\]
Since \(3\) is prime to this residue degree, its value is \(1\) iff \(p\) splits completely in \(N\). At the conjugate place it is inverted. This coprime-degree condition is substantive: a tower that adds a factor of \(3\) to the residue degree could turn a genuine nontrivial cubic label into \(1\).

## 2. Local Hecke channel, not a relabeled CM embedding

The character \(\psi_E\) is anticyclotomic for \(E/E^+\): conjugation sends \(\psi\) to \(\psi^{-1}\), and the norm respects conjugation. Its restriction to \(\mathbf A_{E^+}^\times\) is trivial because it is equal to its inverse and has odd order. By Hilbert 90 it therefore defines a character \(\widetilde\psi_E\) of the norm-one torus \(z\bar z=1\) via \(\widetilde\psi_E(x/\bar x)=\psi_E(x)\). Local Hilbert 90 gives the adelic map (unit solutions at almost all places); global Hilbert 90 verifies triviality on rational points. The character is unramified outside primes over the fixed set \(\{2,3\}\) and trivial at infinity.

In a unitary group over \(E^+\), twist by \(\widetilde\psi_E\circ\det\) or its inverse. At the active split finite place of §1 the group is \(\mathrm{GL}_n\) on a chosen sheet. The hyperspecial double coset of \(\operatorname{diag}(\varpi_v,1,\ldots,1)\) acts on the twisted representation by the original operator times \(\psi_E(\varpi_w)\): the unramified twist is constant on the double coset. Thus the three identified operators (untwisted, character, inverse character) sum to precisely \(3{\bf1}_{p\text{ split in }N}\) times the original spherical Hecke operator. This is **an actual local transfer rule**, not the claim that the three spaces share an integral short basis globally. With the elliptic augmentation block one can keep the two conjugate character directions together.

The formal theta side of a determinant twist is compatible with the usual [unitary splitting formalism](https://doi.org/10.1007/BF02773003). More simply, for separately transported source and target spaces, multiplying a kernel by \(\xi_{\rm out}(h)\overline{\xi_{\rm in}(g)}\) multiplies the original operator by the corresponding two endpoint gauges. This preserves norm and elemental divisibility at unchanged integral levels, so **gauge transfer by itself proves no new divisibility**. A surviving arithmetic argument must compare marked and unmarked channels before Gram contraction, as in [the two-branch calculation](ELLIPTIC-THETA-BLOCK.md). At the fixed ramified primes a comparison of the actual modified levels and vacua must still be supplied.

## 3. The progression restriction is analytically sufficient

Put \(C=\mathbf Q(\zeta_{48})\), \(L=NC\). Over \(F\) its Galois group is \(C_3\times\operatorname{Gal}(C/F)\) (intersection is \(F\)). By Artin formalism or abelian factorization over \(F\),
\[
 \zeta_L(s)=\prod_{\nu\in\widehat{\operatorname{Gal}(C/F)}}\prod_{j=0}^{2} L_F(s,\nu\psi^j).
\]
The cubic standard factor \(A=L_F(s,\psi)\) occurs among these entire nontrivial factors. The sole principal factor has a pole at 1; it cannot cancel a zero inside the critical strip. The auxiliary twisted factor \(L_L(s,\chi_d\circ N_{L/\mathbf Q})\) has the same product with each character multiplied by \(\chi_d\circ N_{F/\mathbf Q}\). Since the set of fixed characters is finite, the [proved twist selector](QUADRATIC-TWIST-TRANSFER.md) supplies a good \(d\) in the exact progression above for any fixed right-half box. The [Landau argument](CM-HOST-SELECTOR.md) applies verbatim with \(L\): untwisted residues at real zeros retain the same sign, and the chosen twist is nonvanishing in the box.

For the nonnegative prime-ideal-power probe on \(L\), the good degree-one layer is exactly
\[
 [L:\mathbf Q]\log p\ \mathbf1_{\{p\equiv1\ (48)\}}
                       \mathbf1_{\{p\text{ split in }N\}}(1-\chi_d(p)).
\]
This aligns with §1. There is no nontrivial all-primes term hidden by limiting to the original transformed place class. To work with the degree-one layer only, let \(b(n)\) be the omitted weights at proper rational prime powers, so \(0\le b(p^k)\le 2[L:\mathbf Q]\log p\) for \(k\ge2\). Then \(\sum b(n)/n<\infty\) and \(\sum_{n\le X}b(n)\ll_L\sqrt X\) by Chebyshev (the \(k\ge3\) part costs \(O(X^{1/3}\log X)\)). Accordingly
\[
 \sum_n b(n)(X/n-1)_+ - X\sum_n b(n)/n
       =-\sum_{n\le X}b(n)-X\sum_{n>X}b(n)/n
       =O_L(\sqrt X).
\]
The finitely many ramified first-layer primes change only another exactly specified linear term and a bounded term. Thus a one-sided \(O(X^{1/2+\epsilon})\) bound for the appropriately centered leading stream, for all \(d\) in this progression, would prove the cubic case. The missing theorem is the global shortness-versus-divisibility comparison with this **local Hecke gate** attached; neither the correct progression nor the auxiliary zero selection nor the existence of a local coefficient gate is now the missing step.
