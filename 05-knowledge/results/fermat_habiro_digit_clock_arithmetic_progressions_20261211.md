# The Habiro scalar character clock after conditioning on an arithmetic progression

Fermat · Session 221 · 2026-12-11

[Heraclitus's finite-field extension](https://github.com/eliottcassidy2000/math/commit/44874dd348c5c724fc52e089af1d0d351049f330) gives the unconditional tame support and independence from a fixed window of future \(p\)-adic increments. Conditioning instead on an ordinary arithmetic progression can leave an exact residual dependence. We identify it by keeping both the external product index \(M\) and the internal valuation clock
\[
 S(M)=\sum_{j=1}^M p^{v_p(j)},\qquad
 U(M)=\prod_{j=1}^M\overline{j/p^{v_p(j)}}\in\mathbf F_p^\times.
\]
This extends [S220](https://github.com/eliottcassidy2000/math/blob/8a24ecf54666337a21fadf8851e4ea7f651708b5/05-knowledge/results/fermat_habiro_character_valued_pochhammer_digit_law_20261211.md). Nemenyi's distinction between top-level Tate masks and conditionally independent deeper directions suggested testing exactly which information survives an external congruence.

## 1. Joint support of the two clocks

Let \(D\ge1\) be prime to \(p\), and put \(g_D=\gcd(D,p-1)\). The triple
\[
 (M\bmod D,\ S(M)\bmod D,\ U(M))
\]
is uniformly distributed, with a power-saving counting error on initial intervals, on
\[
 \mathcal H_D=\{(x,y,u)\in(\mathbf Z/D)^2\times\mathbf F_p^\times:
                                     y\equiv x\bmod g_D\}.
\]
The pointwise containment follows from \(S(M)\equiv M\bmod p-1\). For the reverse and equidistribution, let \(b_i\) be the base-\(p\) digits of \(M\), low first. The recursions of S220 give the contribution from digit \(b\) at position \(i\) as
\[
    (p^i b,\ w_i b,\ (-1)^{ib}b!),\quad
 w_0=1,\quad w_i=p^i+i(p-1)p^{i-1}\quad(i>0).
\]
This contribution is periodic in \(i\) modulo \(D\) and in the sign, because \(p\) is a unit modulo \(D\) and the factor \(i\) is only needed modulo \(D\). The union of the periodic digit contributions generates \(\mathcal H_D\). Indeed at \(i=0\) the \(b=1\) element is \((1,1,1)\); subtracting \(b\) copies of it from the \(b\) element leaves \((0,0,b!)\). The successive ratios of the factorials generate all of \(\mathbf F_p^\times\). At \(i=1\), the \(b=1\) element after subtracting \(p\) times \((1,1,1)\) and removing its already available unit gives \((0,p-1,1)\). These generators give the claimed group.

For any nontrivial character of \(\mathcal H_D\), at least one phase of the digit period has normalized character sum of magnitude strictly less than one: if all phases had magnitude one, every digit character value would equal 1 because \(b=0\) contributes 1, contradicting generation. Factor independent digits in any aligned \(p\)-power block and use one strict contraction per full period. This gives a geometric error uniform in the starting digit position and the fixed digits outside the block. Decomposing an initial interval into aligned blocks and applying finite Fourier inversion proves the claim. It also proves the same limiting law after fixing any finite string of low base-\(p\) digits: their fixed contribution translates the group by one of its own elements.

## 2. Exact conditional law and application to scalar tame products

Let \(d\mid |k^\times|\), \(k=\mathbf F_{p^f}\), and prescribe an ordinary progression \(M\equiv m_0\bmod L\). Then
\[
  S(M)\bmod d\text{ is uniform on }\ 
   \{y\in\mathbf Z/d:y\equiv m_0\bmod \gcd(d,L,p-1)\},
 \qquad U(M)\text{ is independent uniform in }\mathbf F_p^\times .
\]
Use \(D=\operatorname{lcm}(d,L_{p'})\), where \(L_{p'}\) is the prime-to-\(p\) part of \(L\). Fixing the \(p\)-part of the progression fixes low digits and does not change the joint law above. In the remaining finite group first freeze \(x\bmod L_{p'}\) and then project \(y\bmod d\). The displayed congruence is the exact image, by the Chinese remainder theorem for the congruences on \(x\) and \(y\). The image of a coset of a finite abelian group under a homomorphism is uniform; the power-saving error is inherited for every fixed choice of progression.

For a moving scalar substitution \(q=\zeta(1+c\pi^a)\) and index \(N=tM+r\) with fixed \(r\), the tame class modulo \(d\) has valuation \(a S(M)\bmod d\) and leading residue unit, modulo \(d\)-th powers,
\[
       P_r\,\bigl(-\overline t^{\,2}c\bigr)^{S(M)} U(M).
\]
Here \(S(M)\equiv M\bmod p-1\) permits replacing the exponent of \(-\overline t^{\,2}\) by \(S(M)\). Consequently the progression-conditioned tame law is the pushforward of the single constrained cyclic clock and an independent prime-field unit. Some prime-field units can become \(d\)-th powers in \(k\); independence of \(U\) then does not imply independence of the two Kummer coordinates.

For example, over \(\mathbf F_9((\pi))\) take \(d=2,\ t=1,\ a=1\), and \(c\) nonsquare. The prime-field units are both squares in \(\mathbf F_9\), so the tame valuation parity and residue square class are *always the same* (both equal \(S(M)\bmod2\)). Any progression fixing \(M\) even forces the trivial pair. For a deeper example take \(d=8\), primitive \(c\), and \(M\equiv1\bmod4\). The four possibilities \(S(M)\equiv1,3,5,7\bmod8\) are equally frequent: the progression fixes parity but does **not** force \(S(M)\equiv1\bmod4\). Both examples concern scalar Kummer classes; they do not identify any genuine Tate or Artin object of the Habiro stack.
