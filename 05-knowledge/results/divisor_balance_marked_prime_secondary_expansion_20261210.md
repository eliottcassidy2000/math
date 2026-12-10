# The marked divisor-balance count has a negative secondary coefficient

**PROVED** using published unconditional semiprime and prime expansions. The [September divisor-balance session](collatz_mod6_20260917_divisor_balance_family.md) isolated the profile \(p^2qr\) with three distinct primes, proved its leading asymptotic, and left the secondary term open. The collision of the repeated prime with a simple-prime slot contributes at precisely that next order. This is divisor arithmetic, not a Collatz or Pollock theorem.

Let \(N(x)=\#\{p^2qr\le x: p,q,r\text{ distinct primes},\ q<r\}\). Put \(L=\log x\), \(\ell=\log L\), let \(P(s)=\sum_p p^{-s}\), and write \(M\) for the Meissel–Mertens constant for primes. Then
\[
 N(x)=\frac{x}{L}\left[P(2)(\ell+M)-P(3)\right]
               +O\left(\frac{x\ell}{L^2}\right).
\]
The secondary coefficient is \(M P(2)-P(3)\) (about \(-0.0565\)), not \(M P(2)\). Through the next order,
\[
 \begin{split}
 \frac{N(x)}x={}&\frac{P(2)(\ell+M)-P(3)}{L}\\
 &+\frac{P(2)(\ell+C_1)+2P'(2)(1-\ell-M)-P(3)+3P'(3)}{L^2}
    +O(\ell/L^3),
 \end{split}
\]
where \(C_1\) is the standard semiprime expansion coefficient as normalized below.

## Exact role-collision subtraction

Write \(S(y)=\#\{qr\le y:\ q,r\text{ prime},q\le r\}\). For each repeated prime \(p\), first remove pairs \(q=r\), then remove distinct pairs involving \(p\):
\[
 N(x)=\sum_p\left[S(x/p^2)-\pi(\sqrt{x}/p)-\pi(x/p^3)
                              +{\bf1}_{p^4\le x}\right].
\]
The indicator restores the single pair \((p,p)\) that would otherwise be subtracted twice. The square-pair sum is \(O(\sqrt x\log x)\) by the harmonic bound; the indicator total is \(O(x^{1/4})\). The term \(-\sum_p\pi(x/p^3)\) is larger, and yields \(-P(3)x/L\). It cannot be absorbed into a power saving.

## Uniform expansion, including a prescribed bank of repeated primes

The same calculation works with any weights \(w_p\), \(|w_p|\le1\), on the marked repeated prime; they may even be chosen separately for each \(x\). Write \(P_w(s)=\sum_p w_p p^{-s}\) and \(N_w(x)\) for the corresponding signed sum. Every displayed coefficient remains valid with \(P\) replaced by \(P_w\), and all the error bounds are uniform in the weights.

For a formula to every fixed inverse-logarithmic order, use the expansion of [Crișan and Erban, *On the counting function of semiprimes*, Theorems 2.3 and 2.5](https://ora.ox.ac.uk/objects/uuid%3Ab6089b23-456c-4b9f-935e-e0bfea8d08d1). In their normalization \(C_0=M\), and
\[
 S(y)\sim y\sum_{n\ge1}(\log y)^{-n}
             \left((n-1)!\log\log y+C_{n-1}\right).
\]
Let
\[
 F_n(L)=L^{-n}((n-1)!\log L+C_{n-1}),\qquad
 G_n(L)=(n-1)!L^{-n}.
\]
Then for each fixed \(J\ge1\),
\[
 \frac{N_w(x)}x=
 \sum_{\substack{n\ge1,\ j\ge0\\n+j\le J}}
   \frac{2^j P_w^{(j)}(2)F_n^{(j)}(L)
         -3^j P_w^{(j)}(3)G_n^{(j)}(L)}{j!}
 +O_J\left(\frac{1+\ell}{L^{J+1}}\right),
\]
where the derivatives on \(F_n,G_n\) are in \(L\), and those on \(P_w\) in its argument. This is a fixed-order expansion, not a claim that the full formal series converges.

For the uniform error, truncate the outer prime sums at \(L^{J+3}\), using \(S(y),\pi(y)\le y\). For smaller \(p\), both \(\log(x/p^2)\) and \(\log(x/p^3)\) are \(L-O_J(\log L)\), so their prime and semiprime expansions apply uniformly. Taylor-expand in the shift \(-2\log p\) or \(-3\log p\); the remainders at order \(J\) are summable against the outer \(p^{-2}\) or \(p^{-3}\) because all fixed log moments converge. The signs of the Taylor shifts are absorbed by the differentiated prime-zeta factors. Extending each log moment from the cutoff back to all primes costs less than the error by comparison with the corresponding integral over integers. The sums involving square pairs and the correction indicator remain below every fixed inverse-logarithmic order. This proves the uniform formula and the two displayed special cases.

For example, a fixed bank restriction \(p\in\mathcal B\) simply replaces the constants by the marked moments \(P_{\mathcal B}^{(j)}(2)\) and \(P_{\mathcal B}^{(j)}(3)\); omitting all primes below a moving threshold is allowed with the same **absolute** error. That does not guarantee an asymptotic relative error for an arbitrarily sparse bank.

**Scope and next test.** This closes the archived secondary-coefficient question and separates the unmarked semiprime term from the marked-role correction. It gives no effective finite cutoff for the final prime-count crossover observed in September. To certify that cutoff one needs effective semiprime and prime-count error constants plus an exact census over the remaining finite range; an asymptotic coefficient alone cannot provide it.
