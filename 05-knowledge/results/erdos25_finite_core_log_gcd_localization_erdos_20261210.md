# Erdős #25: arbitrary crossing on a finite prime core

**Restricted density theorem.** Fix any finite set of core primes. Their projections may cross arbitrarily, with no local-width bound, no laminarity, and no thin-depth condition. A bound on the logarithmic gcd load of the part outside the core suffices to prove natural density. In particular it suffices that every outside prime occurs in at most a fixed number of rules, with no bound on how many outside factors or core digits a rule contains. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## 1. Hypothesis

Take distinct moduli \(n_i\) and arbitrary residues \(a_i\bmod n_i\); activate at \(x\ge n_i\). Write \(n_i=d_im_i\), with \(d_i\) the full part on a fixed finite prime set \(S\), and \(m_i\) prime to \(S\). Order the rules by the lexicographic key \((m_i,n_i)\) (only this comparison is used; the order need not have finite initial segments). Suppose for every \(i\) with \(m_i>1\),
\[
 \sum_{j:\,(m_j,n_j)>(m_i,n_i)}
 \log\gcd(m_i,m_j) \le M\log m_i
 \tag{1}
\]
for a finite constant \(M\). If every outside prime divides at most \(K\) of the \(m_i\)'s, then (1) holds with \(M=K-1\), by expanding the gcd logarithm prime by prime. Condition (1) does not require uniform bounded prime multiplicity. For instance, disjoint blocks can use \(m_{j,\ell}=p_j r_{j,\ell}\) for \(1\le \ell\le j\), with distinct private \(r_{j,\ell}\ge p_j^{j}\) and disjoint primes across blocks. Each \(p_j\) occurs \(j\) times, but \(M=1\) works.

Write \(U\) for the union of the full, unactivated profinite cylinders. Then the activated integer union has natural density \(\mu(U)\).

## 2. Conditional variance outside the core

Let \(z\) be a core address and \(B_i\) the projection of rule \(i\) onto the core. At \(z\in B_i\), the outside congruence has Haar probability \(1/m_i\). Consider the number \(Y\) of outside hits of any finite set of the rules whose projections contain \(z\), and let \(\lambda=\mathbb E[Y\mid z]\).

For a positive covariance pair with \(m_i\le m_j\), let \(g=\gcd(m_i,m_j)>1\). Its joint hit probability is at most \(g/(m_im_j)\), whether or not the residues are compatible. The useful elementary inequality is
\[
 \frac{g}{m_j}\le\frac{g}{m_i}\le\frac{\log g}{\log m_i}.
\]
Indeed \(m_i=gk\) and \(g^{k-1}\ge2^{k-1}\ge k\) for integer \(k\ge1\). Thus summing each unordered pair once, charged to its earlier rule in the key order, bounds the off-diagonal sum before doubling by \(M\lambda\), by (1). Coprime pairs have covariance zero; rules with \(m_i=1\) have no variance. Therefore
\[
 \operatorname{Var}(Y\mid z)\le(1+2M)\lambda .
 \tag{2}
\]
On every core address with \(\lambda>H\), the conditional Haar mass missing even this finite family is at most \((1+2M)/H\).

## 3. A moving smooth modulus with a uniform counting error

Put \(k=|S|\). At integer cutoff \(X\), keep rules satisfying
\[
 d_i\le D_X=(\log X)^6,\qquad
 n_i\le N_X=X/(\log X)^{12k+6}.
\]
Rules with \(n_i>X\) are inactive. We claim the other omitted rules hit only \(o(X)\) integers, even before taking unions into account. A rule contributes at most \(X/n_i\) activated integers, since its first canonical slot in \([0,n_i)\) is forbidden.

For \(d_i>D_X\), distinctness of \(n_i=d_im_i\) yields
\[
 \sum_{\substack{d_i>D_X\\ n_i\le X}}\frac1{n_i}
 \le (1+\log X)\sum_{\substack{d>D_X\\d\text{ supported on }S}}\frac1d
 \le (1+\log X)D_X^{-1/2}\prod_{p\in S}(1-p^{-1/2})^{-1}=o(1).
\]
For the remaining discarded rules the outside part lies in \([Y_X,X]\), where \(Y_X=X/(\log X)^{12k+12}\). If an outside prime \(p\) occurs among these rules, consider the first such rule in the key order. Every later occurrence in this finite family costs at least \(\log p\) in its load, so their number including the first is at most \(1+M\log X/\log p\). For composite \(m_i\in[Y_X,X]\), charge its least prime divisor, which is at most \(\sqrt X\). There are \(O_M(\sqrt X\log X)\) such rules, so their summed \(1/n_i\le1/m_i\le1/Y_X\) is \(o(1)\). For prime \(m_i\ge Y_X\), the multiplicity is \(O_M(1)\); the reciprocal sum of primes in \([Y_X,X]\) is \(O_k(\log\log X/\log X)=o(1)\), by the elementary bound \(\pi(t)\ll t/\log t\) on each of \(O_k(\log\log X)\) dyadic blocks. The cutoff is therefore valid. It uses distinct full moduli in the smooth-large case and outside gcd sparsity in the late case, not just occupancy of individual projected rectangles.

Define \(Q_X=\prod_{p\in S}p^{\lfloor\log D_X/\log p\rfloor}\le(\log X)^{6k}\); every kept projection modulus divides \(Q_X\). Take any core event \(V\) determined modulo \(Q_X\), including events that change at every cutoff. For a single kept rule, intersect the unactivated congruence with each residue class of \(V\). The result is empty or one congruence modulo \(Q_Xm_i\) in each residue class, since \(d_i\mid Q_X\) and \(m_i\) is coprime to \(Q_X\). The absolute counting discrepancy compared with \(X\) times Haar mass is at most \(Q_X\). For the bound on activated hits only the upper estimate is needed, because activation can only remove hits. Summing this upper error over at most \(N_X\) kept rules gives \(N_XQ_X/X=o(1)\), uniformly in \(V\) and in the subset of rules counted.

## 4. The low-load/high-load split

The finite Haar load on the core is
\[
 L_X(z)=\sum_{i\text{ kept}}\frac{1_{B_i}(z)}{m_i}.
\]
The cutoffs grow monotonically once \(X\) is large and every fixed rule is eventually kept, so \(L_X\uparrow L=\sum_i1_{B_i}/m_i\). Let \(V_X=\{L_X>H\}\), measurable modulo \(Q_X\). By (2), \(\mu(V_X\setminus U)\le(1+2M)/H\), taking \(V_X\) as a core cylinder event on the full profinite group.

Let \(U_J\) be a fixed finite prefix of unactivated cylinders, in the original enumeration or increasing order of \(n_i\). Split the integer hits into those in \(V_X\) or \(U_J\), the kept tail hits outside \(V_X\), and the \(o(X)\) discarded contribution. The first count uses the periodic set \(V_X\cup U_J\); its period divides \(Q_X\) times the fixed prefix lcm, hence it has normalized count at most
\(\mu(V_X\cup U_J)+o(1)\le\mu(U)+(1+2M)/H+o(1)\).
For the second use the uniform counting estimate in Section 3, then sum the resulting Haar contributions:
\[
 \frac{\#\text{ kept tail hits outside }V_X}{X}
 \le o(1)+
 \int 1_{\{L_X\le H\}}
      \sum_{\substack{i>J\\i\text{ kept}}}\frac{1_{B_i}}{m_i}\,d\mu_S .
\]
The integrand is bounded by \(H\). It vanishes eventually where \(L>H\), and tends to \(\sum_{i>J}1_{B_i}/m_i\) where \(L\le H\) (the inequality is inclusive, so there is no boundary issue at equality). Dominated convergence first as \(X\to\infty\), then as \(J\to\infty\), kills this error for fixed \(H\). Now send \(H\to\infty\). The lower density is at least \(\mu(U)\) by finite-prefix periodicity. This proves the theorem.

### A uniform finite-cutoff version

The same split at \(H=1\), with no prefix, also gives
\[
 \sup_{\text{families with fixed }S,M}
 \big(\alpha_X-(2+2M)\mu(U)\big)
 \ll_{S,M}\frac{\log\log X}{\log X}
\]
for large \(X\), where \(\alpha_X\) is the normalized activated count. In fact, Cauchy–Schwarz and (2) give
\(\Pr(Y>0\mid z)\ge L_X(z)/(L_X(z)+1+2M)\) when \(L_X>0\). Thus for every \(z\), the sum of the high-region indicator and the low-region load, \(\min(1,L_X(z))\), is at most \((2+2M)\mu(U\mid z)\). Integrate and apply Section 3 to the low part, while counting the high periodic region at discrepancy at most \(Q_X\). The discarded contribution has the displayed uniform error, dominated by the short high-prime range. This finite-cutoff estimate does not replace the upper bound with coefficient one in the density proof.

### Scope and next gap

At the start of a cutoff the finite-core atlas has only polylogarithmically many residue classes, but it is allowed to grow: the explicit counting error is what permits moving it with \(X\). Individual box occupancy alone cannot justify such a moving-chart comparison, as the [digital rectangle obstruction](erdos25_bit_reversal_rectangle_capacity_obstruction_erdos_20261210.md) shows. Condition (1) can be weakened in two logically separate ways: one needs both conditional Haar coverage at high load and a sufficiently sparse very-late outside denominator tail. Replacing fixed \(S\) by an increasing prime window additionally needs the CRT period and the high-\(d_i\) reciprocal tail controlled together. These requirements are not known in the unrestricted problem.
