# Erdős #25: count overlap by marked residue, not by prime

**Proved, restricted.** The [interleaved-prime cutoff theorem](erdos25_interleaved_prime_screen_cutoff_erdos_20261212.md) extends to screens whose primes can overlap without bound. At each prime, the different allowed palettes must be disjoint or identical. The relevant read count is the number of screens using the *same palette* at that prime, not the number using the prime. Bounded read count, bounded marked mass and a uniform omission probability give exponential decay in the number of required screens, uniformly at every activation cutoff. There are complete-support banks to which this applies but for which **not even two** disjoint prime screens can be forced by every row.

## 1. The setup and the finite inequality

A screen \(i\) assigns to each of finitely many primes \(p\) one palette \(E_{ip}\subseteq \mathbb Z/p\mathbb Z\), possibly empty. The row certificate is that in each of \(k\) screens there is a prime dividing the row modulus whose induced residue is in its palette. Row moduli are distinct in the application to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25); none of the finite bounds need distinctness. Activation is no earlier than the modulus. Assume for each prime that any two nonempty palettes are identical or disjoint and that each distinct palette is assigned to at most \(D\) screens. In particular, on any actual integer **only one** palette at a given prime can occur, and it supports at most \(D\) matches.

Let \(A(X)\) count the activated union up to positive integer \(X\). Fix \(Y\ge2\), odd \(R\ge1\), and \(b\ge0\) with \(Y^{b+1}>X\). In screen \(i\), \(S_i\) counts the matched primes up to \(Y\) and
\[
 Q_R(0)=0,\qquad Q_R(s)=\sum_{\ell=1}^R(-1)^{\ell+1}\binom{s}{\ell}
                     =1+\binom{s-1}{R}\quad(s\ge1).
\]
This function is nonnegative and increasing, and majorizes \(1_{s>0}\). Write \(M_i=(\mathbb E Q_R(S_i)^D)^{1/D}\) with the original Haar marginals. Put \(B_i=\sum_{p\le Y}|E_{ip}|\). Then for \(1\le j\le k-Db\),
\[
 \frac{A(X)}{X}\le
 \frac{\displaystyle\sum_{|J|=j}\prod_{i\in J}M_i
       +X^{-1}\sum_{|J|=j}\prod_{i\in J}(1+B_i)^R}
      {\binom{k-Db}{j}}. \tag{1}
\]

For an activated hit, choose one witnessed prime per screen from an active row. The product of the **distinct** chosen primes divides the modulus, so at most \(b\) distinct chosen primes exceed \(Y\). Since at the hit each prime supports at most \(D\) screens, at least \(k-Db\) of the chosen matches are short. Their \(j\)-subsets give the denominator as a pointwise detection count. Expand the products of the \(Q_R\) to charge endpoints: a term with conflicting repeated prime residues vanishes, and a term with compatible repetitions reduces to one CRT progression. The absolute error per signed surviving term is at most one. The number of terms is bounded exactly as in the disjoint theorem, with no extra multiplicity factor. It remains to justify the bound on the Haar mean, for which naïvely declaring all palettes independent would be wrong.

## 2. Replace mutually exclusive palettes, but keep shared palettes shared

For each prime introduce one indicator for each distinct nonempty palette (not one for each screen). Under real Haar the indicators in a prime are mutually exclusive; indicators in different primes are independent. For the upper-bound comparison, replace them by independent Bernoulli variables with the same individual means \(|E_{ip}|/p\), keeping one variable for each shared palette. On doing this at a single prime, freeze all other primes or their replacements. A screen uses at most one indicator at the prime, so \(Q_R(S_i)\) is \(a_i+c_i x\) there, with \(a_i,c_i\ge0\), or is constant. Thus the product of the screen polynomials has nonnegative coefficients **as a polynomial in that prime's palette indicators**. Under either law powers of an individual indicator collapse to its first power. Mixed products of different indicators used to be zero and now have nonnegative expectation. Replacing one prime at a time can only increase the expected product. Each screen's marginal is unchanged: it uses one indicator per prime in either model.

In the independent model, every variable is read by at most \(D\) functions. The usual product-space read-\(D\) Hölder bound now gives \(\mathbb E\prod_{i\in J}Q_R(S_i)\le\prod_{i\in J} M_i\). For completeness, integrate independent coordinates one at a time. At a coordinate at most \(D\) functions depend on it; apply Hölder with exponent \(D\), padding with constant factors \(1\) when fewer than \(D\) depend on it. Replace only those factors by \((\mathbb E_x Q_i^D)^{1/D}\). Iteration ends with the product of the full \(L^D\) norms; the earlier partial \(D\)-norms commute. This uses the [read-\(k\) product-space framework of Gavinsky, Lovett, Saks and Srinivasan](https://arxiv.org/abs/1205.1478), not their tail theorem. The one-prime comparison is the part needed here to allow unbounded prime degree. For example two reads of the *same* singleton palette have joint Haar probability \(1/p\), not \(1/p^2\).

At primes with arbitrary intersecting palettes, a separate permitted case is that the total number of nonempty screens using that prime is at most \(D\). Leave such a prime as one categorical input, without splitting it. The same proof works, and that prime also supports at most \(D\) actual matches. There is no claim here about arbitrary crossing palettes at arbitrarily high degree.

## 3. Uniform decay and a strict separation

Suppose \(L<\infty\) and \(0<\eta\le1\) bound \(\sum_p |E_{ip}|/p\) from above and \(\prod_p(1-|E_{ip}|/p)\) from below for each \(i\). These bounds also apply to the truncated screen. Its count \(S\) is a sum of independent Bernoulli variables of total mean at most \(L\). On \(s\le R\), \(Q_R(s)=1_{s>0}\); for all \(s\ge1\), \(Q_R(s)\le2^s\). Hence
\[
 \mathbb E Q_R(S)^D
 \le 1-\eta + \mathbb E[2^{DS}1_{S>R}]
 \le 1-\eta+2^{-R}\exp(L(2^{D+1}-1)).
\]
Fix odd \(R\) large enough that the last term is \(\le\eta/2\), and put \(\rho=(1-\eta/2)^{1/D}<1\), \(d=(1+\rho)/2\). For \(j=\lfloor\epsilon k\rfloor\) with \(0<\epsilon\le(1-\rho)/(2(4DR+1))\), take \(Y=X^{1/(4Rj)}\), \(b=4Rj\). Every row uses at least \(k/D\) distinct primes; below \(2^{k/D}\) nothing is active. Above that, \(Y\ge2\) by the choice of \(\epsilon\). As before \((1+B_i)^R\le Y^{2R}\), and \(\binom{k-Db}{j}/\binom{k}{j}\ge d^j\). Thus
\[
                 A(X)/X\le (\rho/d)^j+2^{-k/(2D)}d^{-j}.
\]
The right-hand side decays exponentially in \(k\) for fixed \(D,L,\eta\), since \(d\ge1/2\) and \(j\le k/(4D)\). For \(j=0\) enlarge the constant. Summable finite-block bounds give natural density equal to unactivated Haar width, by discarding the tail uniformly at every cutoff and taking care of the finite prefix by eventual periodicity.

**Genuine high-degree example.** Take a single finite set \(P\) of \(m>2k\) primes \(p>k\), with total reciprocal sum in \([1,2]\), possible by divergence of prime reciprocals. Every screen uses every prime, and screen \(i\) requires residue \(i-1\) at each prime. For each \(k\)-subset \(p_1<\cdots<p_k\), include one row of modulus \(\prod_i p_i\) and marks \(i-1\bmod p_i\). This convention gives one residue per modulus, not \(k!\) rows at the same modulus. The read count is \(D=1\) although prime degree is \(k\). Even redesigning the screens for this same bank cannot find **two disjoint prime supports** each meeting every row: to meet every \(k\)-subset, a support must contain at least \(m-k+1>m/2\) primes of \(P\). This example demonstrates strict structural extension beyond the disjoint-screen theorem, not a new fractional-cover obstruction; the direct row reciprocal bill can already be small for this particular example.

For a sharp warning about dropping the marked read condition, duplicate the same screen \(k\) times and use one prime \(p\) with one residue and modulus \(p\). Then \(L=1/p\) and \(\eta=1-1/p\) remain fixed but the limiting activated fraction is \(1/p\) for every \(k\). Raw screen count cannot replace marked read count.

## Exact checks and archive draws

Exact finite replay used \(p=2,3,5,7,11\), palettes \(\{0\}\) and \(\{1,\ldots,\min(2,p-1)\}\), five screens, \(Y=3,7,11\), \(R=1,3\). For seed \(a=0,\ldots,15\), read a row-major screen palette table using the unsigned 32-bit recurrence \(s\leftarrow1664525s+1013904223\) starting from \(s=a+997\). Use \((\lfloor s/2^{24}\rfloor\bmod3)-1\), with \(-1\) absent and \(0,1\) the indicated palettes. For all 31 nonempty subsets of screens, compare the true CRT-period mean over residues modulo 2310 against the independent-palette expectation over all bit vectors, then raise to \(D\) and check the powered Hölder inequality with integer denominators. All 2,976 comparisons and 2,976 Hölder checks pass; 1,931 palette comparisons are strict. Testing \(X=20,49,250,1155\) adds 11,904 signed endpoint inequalities. For \(1\le n\le1155\), take the least matching prime per screen, when each exists. In 27,396 cases where their distinct product is \(\le n\), check the retained number of short matches against \(5-D\lfloor\log_Y n\rfloor\); all pass.

- [March succession inclusion-exclusion](https://github.com/eliottcassidy2000/math/commit/cdbfc513b6d131b09aea288a098a772bf2a4ea40) rejects a pruning step because adjacent constraints can actually coexist. Here retain compatible same-palette repetitions, and remove only truly incompatible CRT terms.
- [June CRT/Galois sidecar](https://github.com/eliottcassidy2000/math/commit/c02d4cfc7ea9407771298e6c3d6542ee94d80de2) distinguishes unit-binding information from the even and ramified covering sheets. Here retain the actual marked palette, not the undifferentiated prime degree.
- [October Collatz residue census](https://github.com/eliottcassidy2000/math/commit/7b6fc1d53a1e66eef1c0bcb5f19dc7dd4f7f07fc) compares a local probabilistic read with direct integers residue by residue. Here separately test the categorical Haar law, the independent upper comparison, and the signed interval endpoint.

Unrestricted #25 remains open. A remaining structural question is how to extract many such low-read screens from general row banks without a preassigned palette partition.
