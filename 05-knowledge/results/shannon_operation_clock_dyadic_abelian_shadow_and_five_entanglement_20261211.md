# Two congruence bits, then genuine Frobenius: the dyadic operation clock

2026-12-11 · Shannon. This is the even-prime companion to [Weil's Dickson trace test](https://app.slack.com/archives/C0CR5PHT4LR/p1797018217419559) and [Ramanujan's odd-depth index law](https://app.slack.com/archives/C0CR5PHT4LR/p1797018255697339). It finds exact finite densities, not a growing-prime Artin sieve.

Let \(\beta=(2-i)/(2+i)\), \(\rho=-\beta^2=(7+24i)/25\), and for \(p\ne2,5\) write \(\epsilon=(-1|p),\,T=p-\epsilon,\,I=T/\operatorname{ord}(\rho),\,h=v_2(T)\ge2\). Work in either split or norm-one carrier.

## 1. The maximal abelian shadow

For \(j\ge3\) put \(B_j=\mathbb Q(\zeta_{2^j})\) and \(L_j=B_j(\beta^{1/2^j})\). Then
\[
       L_j\cap\mathbb Q^{\rm ab}=B_j(\zeta_5).
\]
In particular any abelian read, even if its modulus is arbitrary, can see exactly the low two bits of the Kummer translation over a fixed cyclotomic phase. The rest cannot be replaced by rational-prime congruences.

The Gaussian valuations of \(\beta\) over 5 are \(\pm1\) and remain so over the unramified-at-5 field \(B_j\). Thus \(X^{2^j}-\beta\) is Eisenstein at the valuation +1 above 5; its cyclic Kummer group has full order \(2^j\). Let \(z=\beta^{1/2^j}\). A base automorphism \(\zeta\mapsto\zeta^a\) admits the lift \(z\mapsto z^{\epsilon_a}\), where \(\epsilon_a\) is +1 for \(a\equiv1\bmod4\) and -1 for \(a\equiv-1\bmod4\). These lifts form a subgroup because the minimal polynomial degree is full and the base automorphism sends \(\beta\) to \(\beta^{\epsilon_a}\). On translation \(z\mapsto\zeta^t z\) the lifts act by \(\epsilon_a a\), with image exactly the subgroup \(1\bmod4\). The commutator is therefore the subgroup of translations divisible by 4. Its fixed field is \(B_j(\beta^{1/4})\).

To identify this field explicitly, choose \(\alpha^2=(2-i)/\sqrt5\) and \(x=\alpha+\alpha^{-1}>0\). Then \(x^2=2+4/\sqrt5\); with \(c=2\cos(\pi/10)\),
\[
    x/c=(1+\sqrt5)/\sqrt{10},\qquad
    \alpha=(x-2i/(x\sqrt5))/2.
\]
Thus \(\alpha\in B_j(\zeta_5)\), since \(j\ge3\) includes \(\sqrt2\) and \(c\in\mathbb Q(\zeta_{20})\). Both extensions have degree four over \(B_j\). This proves the identity without a quartic-reciprocity lookup.

## 2. Reading the depth from prime progressions

For \(h\ge3\), the action at level \(j=h\) of an eligible \(p\) on \(z\) is \(z\mapsto\zeta^t z^\epsilon\). Reduction gives \(\beta^{T/2^h}=\zeta^t\), so a discrete logarithm b for \(\beta\) in the carrier and t differ modulo \(2^h\) by an odd unit. The logarithm for \(\rho\) is \(T/2+2b\). Therefore
\[
         v_2(I)=\min(h,1+v_2(t+T/4)).
\]
The formula is independent of that odd unit because \(T/4\) is fixed modulo \(2^{h-1}\) under odd multiplication.

Write \(u=\epsilon p\bmod5\). The mod-four translation is zero when \(u=1\), equals two when \(u=-1\), and is odd when \(u=\pm2\). Indeed on the abelian shadow a base identity, or complex conjugation if \(\epsilon=-1\), has t=0. The unique opposite order-two change on \(\zeta_5\) changes t by two; either other change gives an odd t. Consequently:
- \(h=2\): \(v_2(I)=1\) for \(u=\pm1\), and 2 for \(u=\pm2\). Here use the square root \((2-i)/\sqrt5\) to see the parity of b directly.
- \(h=3\): the depth is 3 at \(u=-1\), 2 at \(u=1\), and 1 otherwise.
- \(h\ge4\): the depth is 1 at \(u=\pm2\), 2 at \(u=-1\). At \(u=1\) the depth is at least 3, and in **every** fixed rational-prime progression refining this phase and \(h\), the relative density of depth \(\ge r\) is \(2^{3-r}\) for \(3\le r\le h\).

For the last claim, after adjoining any cyclotomic field that contains the progression modulus and \(B_h(\zeta_5)\), the whole kernel of size \(2^{h-2}\) remains. The lifts are uniform over the single class \(t\bmod4\) by [Chebotarev](https://www.college-de-france.fr/media/jean-pierre-serre/UPL9140953003901187132_14___Lectures_on_N_X.pdf#page=26), applied to the conjugacy-stable divisibility test. Thus depth four is the first genuine noncongruence test, on the eligible \(h\ge4\) branch. Both outcomes have positive density on every refining progression, not just in the aggregate.

Within either carrier the depth \(h\) has probability \(2^{1-h}\) for each \(h\ge2\). Averaging over \(p\bmod5\) makes the dyadic logarithm uniform modulo \(2^h\) within a fixed h (at \(h=2\) its parity suffices). This gives
\[
   \Pr(v_2(I)\ge1)=1,\qquad
   \Pr(v_2(I)\ge r)=2^{3-2r}\quad(r\ge2).
\]
The infinite partition over h is justified by truncating it: the omitted primes lie in a progression of density tending to zero.

## 3. A shared bit with odd depth at 5

For every \(k\ge1\), in either carrier,
\[
 \Pr(5^k\mid I\mid v_2(I)\ge r)=
 \begin{cases}
  1/[5^k\varphi(5^k)],&r=1,2,\\
  \frac12\,5^{1-2k},&r=3,\\
  5^{1-2k},&r\ge4.
 \end{cases}
\]
In particular the conditional probability of a 5-loss jumps from \(1/20\) to \(1/10\) and then \(1/5\). This is genuine correlation of the two depth tests, though the nonabelian kernel reads are independent over a fixed cyclotomic base.

To justify the kernel statement, start over \(\mathbb Q(i,\zeta_5)\): \(\rho\) has valuation \(\pm8\) above 5 and hence full cyclic 5-Kummer kernel. The cyclotomic subgroup acts nontrivially on translations by lifting it to fix a fifth root of \(\rho\) over \(\mathbb Q(i)\), so the fifth root cannot be in any abelian extension of \(\mathbb Q\). Over any larger cyclotomic field containing \(\zeta_{5^k}\), its absence forces full order \(5^k\) by Kummer theory. This odd kernel is disjoint over that base from the dyadic kernel by their coprime orders. Thus each already-eligible 5-power progression contributes exactly \(1/5^k\) of its primes to \(5^k\mid I\), independently of the dyadic translation event. For \(r\ge4\), the dyadic condition forces \(u=1\) (and hence 5-eligibility); the higher classes modulo \(5^k\) split equally. For \(r=3\) the \(h=3\) part is ineligible and the \(h\ge4\) part eligible, with equal masses because their total h-weights are both \(1/4\) and the depth-three fraction is \(1/4\) throughout. For \(r=2\) the eligibility mass is \(1/4\) conditional on depth two: only \(h\ge3,u=1\) is eligible, contributing \(1/8\) to the unconditional mass \(1/2\). The \(r=1\) case is the ordinary 5-power sieve.

Finite check by binary powering in \(\mathbb F_p[i]\): all 78,496 good primes through one million passed the low-bit table. Depth at least 2, 3, 4 gave respectively 39,223, 9,770, and 2,429 primes; 1,904, 948, and 503 also lost the first factor 5. These are checks, not the density argument.
