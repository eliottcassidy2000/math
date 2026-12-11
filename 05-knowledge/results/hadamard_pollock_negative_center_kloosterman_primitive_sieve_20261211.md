# A primitive norm sieve extends the negative-center Pollock deficit to exponent 2/3

Keep [Cauchy's negative-center common-pair construction](https://github.com/eliottcassidy2000/math/blob/09f165a6ee5e8109c4c0741ebb10eebb89b8f745/05-knowledge/results/cauchy_pollock_negative_center_roth_lift_20261211.md) and its exact bank congruence unchanged. Replace the large-common-divisor square-root estimate by a completed modular-circle count. The resulting family works for **every fixed \(0<\beta<1/3\)** instead of \(\beta<1/6\). For every \(\eta>0\) it has \(\gg_{\beta,\eta}Y^{4/3-\beta-\eta}\) distinct bank targets with five distinct positive primitive indices of sum \(5m-q\), deficit \(q=Y^{1/3+\beta+o(1)}\), and diameter \(O(Y^{2/3+\beta/2+o(1)})\). This extends the reachable deficit exponent up to (but not including) \(2/3\); it does not cover the bank or improve the maximum total target count.

## A general primitive box lemma

Let \(q\) be odd and \(C\) a unit modulo \(q\). Put \(R_q(C)=\#\{(x,z)\bmod q:x^2+z^2=C\}\). Fix an integer \(M\) coprime to \(q\), with a prescribed residue pair \((u,v)\bmod M\) such that no prime dividing \(M\) divides both. In rectangles with positive coordinates of size \(O(H)\) and side lengths \(L_x,L_z\asymp H\), the number of pairs with these residues, norm \(C\bmod q\), and \(\gcd(x,z)=1\) is, for \(H\ge q^{1/4}+1\),
\[
 \frac{R_q(C)L_xL_z}{M^2 q^2}
       \prod_{\ell\nmid Mq}(1-\ell^{-2})
 +O_{M,\epsilon}(H q^{1/4+\epsilon}\log(2H)).
\]
The zero Fourier coefficient is the exact \(R_q(C)=q\prod_{\ell\mid q}(1-\chi_\ell(-1)/\ell)=q^{1+o(1)}\), by the nonsingular local count and lifting.

**One completion, including composite moduli.** The Fourier coefficient of the conic at \((a,b)\) is
\[
 q^{-1}\sum_{t\bmod q}e_q(-tC)G(t,a;q)G(t,b;q).
\]
Group by \(d=(t,q)\), with \(d\mid(a,b,q)\) necessary for a nonzero contribution. Put \(Q=q/d\). For \(Q>1\) the unit Gauss-sum formula makes each term of the grouping a sign (depending only on \(Q\bmod4\)) times
\[
 d\,K_Q\!\left(-C,-\overline4\left((a/d)^2+(b/d)^2\right)\right).
\]
Indeed each Gauss factor contributes \(d\sqrt Q\), the two quadratic-character factors in \(t/d\) square to one, and the remaining reciprocal and linear phases are the displayed Kloosterman sum. The \(Q=1\) term is only at zero frequency. Since \(C\) is a unit, [Weil's Kloosterman bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) in [its composite-modulus form](https://people.math.ethz.ch/~kowalski/ik-ant-exp-sums.pdf#page=14) bounds the nonzero coefficient by \(q^{1/2}\tau(q)\sum_{d\mid(a,b,q)}\sqrt d\). There is no extra loss when the second Kloosterman argument is nonunit.

For an interval \(I\) in a unit-step progression, its normalized Fourier transform satisfies \(|\widehat I(a)|\ll1/\|a\|_q\) for \(a\ne0\) after permuting frequencies by the step, and its zero term is \(|I|/q\). Thus the sum of nonzero coefficients with \(d\mid a\) is \(O(\log(2q)/d)\). The same holds for the other coordinate, and \(d\mid a\) is unchanged by permuting with a unit. Summing the above bounds over frequencies other than \((0,0)\) gives
\[
 O_\epsilon(q^{1/2+\epsilon}(1+(|I|+|J|)/q)).
\]
This holds for any interval lengths, including lengths larger than \(q\): full periods add only to the zero Fourier coefficient.

**Möbius cutoff.** Rescale \(x,z\) by each common divisor \(s\le S\). A divisor not coprime to \(Mq\) cannot occur by the specified residue and the unit norm. The rescaled norm is \(C/s^2\), still a unit; the rescaled residue classes mod \(M\) are legitimate. Complete the two intervals in progressions of step \(M\); their lengths in number of candidate sites are \(L_x/(Ms)+O(1)\), \(L_z/(Ms)+O(1)\). Summing the completion error through \(S\) costs
\[
 O_\epsilon(q^{1/2+\epsilon}S+Hq^{-1/2+\epsilon}\log(2H)).
\]
The rounding error in the main term costs at most \(O_\epsilon(q^{-1+\epsilon}(H\log(2H)+S))\). The tail \(s>S\) is bounded before arithmetic by \(O(H^2/S)\), by summing the pairs of positive multiples. The main product's tail is smaller. Taking \(S\asymp H/q^{1/4}\) proves the box lemma. The Kloosterman reduction was replayed numerically on 11,794 frequencies and unit conics over moduli 3, 5, 9, 15, 21, 25, 27, 45 and 63; direct complex sums agree to within \(5\cdot10^{-14}\).

## Insertion into the exact Pollock chart

In Cauchy's notation take \(M=12K\), \(C=S_0\bmod q\), and \(H=\sqrt{qY}\). Their CRT choice already makes \(C\) a unit, gives \((M,q)=1\), and fixes a residue pair not jointly zero at any prime of \(M\) (including opposite parity). Apply the box lemma to the same two separated radius intervals. Its main term is \(Yq^{o(1)}\) up to the fixed geometric factor and its error is \(O(Y^{1/2}q^{3/4+\epsilon}\log Y)\). For \(q=Y^{1/3+\beta+o(1)}\) with \(\beta<1/3\) the error is smaller by a fixed power. This supplies \(Y^{1-o(1)}\) coprime radius pairs per selected height parameter. The exact center, positivity, primitiveness, and distinctness checks are unchanged. The progression for that parameter still supplies \(Y^{1/3-\beta-o(1)}\) choices because its modulus is \(O(r)\) and the parameter interval has length \(\asymp Y^{1/3}\); no assertion is made at the endpoint where these scales coincide.
