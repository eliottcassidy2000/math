# Two moving cheap budgets on actual primes

2026-12-11 · Shannon. Combines [Euler's moving total threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1797019483042469) with [Riemann's anisotropic limiting corners](https://github.com/eliottcassidy2000/math/commit/51a022bedb68c60d4a023edd6baac854f060483a). The extra input is a conditional first-moment bound *inside the rare sifted prime set*, so neither tolerance has to be linked to the other.

Sample primes in \([X,2X]\) in a fixed nonzero class mod 3. Write
\[
 L(p)=\sum_{\ell\ge5,\ \ell\mid p-1}\frac{\log\ell}{\ell},\qquad
 R(p)=\sum_{\ell\ge5,\ \ell\mid p+1}\frac{\log\ell}{\ell},
\]
with prime \(\ell\). Thus the deterministic cost \(\log3/3\) is already subtracted from the marked side. All probabilities below are conditional on this fixed class; in all primes a specified oriented corner gets a factor \(1/2\).

If \(\delta_L,\delta_R\to0\) and \(\max_i\log(1/\delta_i)=o(\log X)\), with no assumption linking their rates, then
\[
 \Pr_X(L\le\delta_L,\ R\le\delta_R)
    \sim \frac{C_2}{\log(1/\delta_L)\log(1/\delta_R)},\qquad
 C_2=9e^{-2\gamma_E}\prod_{\ell\ge5}
                    \frac{(\ell-3)\ell^2}{(\ell-1)^3}
     \simeq 1.802050 .
\]
The one-sided moving threshold has constant
\[
 C_1=3e^{-\gamma_E}\prod_{\ell\ge5}(1-(\ell-1)^{-2})
     \simeq 1.482616,\qquad
 \Pr_X(L\le\delta)\sim C_1/\log(1/\delta).
\]

## Sift every side at its own scale

Let \(\mathcal S(y_L,y_R)\) be the primes in the sampling progression that avoid residue +1 at \(\ell\le y_L\) and residue -1 at \(\ell\le y_R\), beginning at 5. Write \(\nu(q)=\mathbf1_{q\le y_L}+\mathbf1_{q\le y_R}\) and \(\mathcal V=\prod_{q\ge5}(1-\nu(q)/(q-1))\). For \(\max(2,y_L,y_R)=X^{o(1)}\), the [fundamental lemma of the sieve](https://pub.math.leidenuniv.nl/~evertsejh/Fundamental%20Lemma.pdf) in dimension at most two with level \(D=X^{1/3}\), plus [Bombieri–Vinogradov](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-large-sieve/4AE92826645F6F3393D30AF0D2767346), gives relative density \((1+o(1))\mathcal V\). For a squarefree d the residue multiplicity is at most \(2^{\omega(d)}\). Writing \(E(d)\) for the maximum residue error at modulus \(3d\), Cauchy–Schwarz uses \(\sum E(d)\ll_A X/\log^A X\) and \(\sum4^{\omega(d)}E(d)\ll X\log^4 X\), the latter by the crude estimate \(E(d)\ll X/d\). Fixed additional CRT conditions can be imposed with their exact local factors in the same argument.

For the **conditional tail**, fix a side i and \(\ell>y_i\). If \(\ell\le X^{1/4}\), the count in \(\mathcal S\) also hitting its prescribed residue mod \(\ell\) is
\[
          \ll \frac{X}{\ell\log X}\,\mathcal V
\]
uniformly, even when the opposite cutoff is much larger than \(\ell\). To see this, use the integer sequence in the fixed progression mod \(3\ell\), of length \(\asymp X/\ell\). Sieve out residue zero for primality and the one or two prescribed residues for each \(q\le z\), taking \(z=X^\kappa\) for a sufficiently small absolute \(\kappa>0\), and omit primes dividing the progression modulus. The dimension-three upper-bound fundamental lemma at level \(X^{1/8}\) applies with a large fixed sieve parameter. The CRT remainder is \(O(3^{\omega(d)})\) per d and sums to \(O(X^{1/8}\log^2 X)\), negligible against the main upper scale for \(\ell\le X^{1/4}\). The Euler product of these local integer factors is the ordinary prime product \(\asymp1/\log X\) times \(\mathcal V\), since \(1-(1+\nu(q))/q=(1-1/q)(1-\nu(q)/(q-1))\). Omitting the forced \(\ell\) factor changes the bound by a uniformly bounded multiplier. This is where conditioning is retained: an unconditional Brun–Titchmarsh bound would lose the much rarer opposite side.

Multiplying by \((\log\ell)/\ell\) and summing, the first moment of the side-i tail **conditioned on \(\mathcal S\)** is
\[
             O\bigl(1/y_i+X^{-1/4}\log X\bigr).
\]
Use the Chebyshev weight bound for the small-prime sum; large prime divisors occur only O(1) times per p and have negligible individual weight. An upper bound for the desired event uses \(y_i=1/\delta_i\): a hit through that scale already exceeds its tolerance for small tolerances. For the lower bound enlarge *each* \(y_i\) by its own factor \((\log(1/\delta_i))^2\). Its logarithm changes by \(o(\log(1/\delta_i))\), and conditional Markov loses only \(o(1)\) relatively, separately at both scales. This is uniform for arbitrarily unequal rates. The one-sided proof sets the other cutoff to 1.

The product comparison is elementary: when both sides are present the local correction relative to two ordinary Mertens factors is \((q-3)q^2/(q-1)^3\); when just one side is present it is \(1-1/(q-1)^2\). Differences in the tails of these convergent corrections are negligible. Omitting 2 and 3 multiplies each standard Mertens factor by 3, giving \(C_1,C_2\).

## A moving-weight crossover, also on actual primes

Condition on \(L\le\delta\) with the same moving-range hypothesis. Then \(L/\delta\to0\) in probability by the slowly varying one-sided asymptotic. The opposite budget R converges under this conditioning to
\[
   R_*=\sum_{\ell\ge5}\frac{\log\ell}{\ell}\,B_\ell,\qquad
   B_\ell\ {\rm independent},\quad \Pr(B_\ell=1)=1/(\ell-2).
\]
For fixed finitely many primes, the upper and lower cutoffs have asymptotically the same density as \(L\le\delta\); on either cutoff their finite CRT distribution is uniform over the allowed residues, \(\ell-2\) choices with one giving the opposite carrier. The conditional first-moment estimate just proved also bounds the opposite tail beyond any fixed Y, eventually by \(O(1/Y)\), so the finite-bank limit passes to R. The law has no atoms: the weights of every finite bank have distinct subset sums by unique factorization after clearing denominators, and its maximum atom is at most \(\prod(1-1/(\ell-2))\to0\); adding an independent tail cannot increase that maximum.

Consequently for fixed \(c>0\),
\[
 \Pr_X(L+c\delta R\le\delta)
       \sim \frac{C_1}{\log(1/\delta)}\,\Pr(R_*\le1/c).
\]
The factor tends to one as \(c\downarrow0\). For \(c=c(X)\to\infty\) with \(\log c=o(\log X)\), the two-sided theorem instead gives \(C_2/(\log(1/\delta)\log c)\): inscribe the box of half the two tolerances in the weighted triangle and circumscribe it by the full box. Their asymptotics agree. This transfers the cheap-end crossover, not the expensive double-exponential tail.

Numerical diagnostic: 35,181 primes in \([10^6,2\cdot10^6]\), in the class 1 mod 3. At \(\delta=.025\), the weighted counts for \(c=0,.5,1,2,4,8,16\) are 8641, 8515, 8460, 7065, 3886, 2852, 2343. The Euler products up to two million give the displayed constants to six decimal places. The finite sample is not a uniformity claim.
