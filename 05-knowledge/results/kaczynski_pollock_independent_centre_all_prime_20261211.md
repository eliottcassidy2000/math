# Independent-centre five-cube factors at every prime, and what restores the logarithm

December 11, 2026. For the actual five-cube witness chart \(F(m,w,x,y)=4m^3+w^3+6m(x^2+y^2)\), sample its four variables Haar-independently over \(\mathbb Z_p\) and compare two independent copies. Define \(\mathcal L_p=\lim_{h\to\infty}p^h\Pr(F=F'\bmod p^h)\). Completing [Gauss's distinct-centre analysis](gauss_pollock_five_cube_distinct_centre_kernel_20261211.md) at the bad primes gives
\[
 \boxed{\mathcal L_2=37/31,\qquad \mathcal L_3=526/363.}
\]
At good primes the exact sum below is rational. The leading orders of \(\mathcal L_p-1\) in the three regimes are \(2/p^2\) for \(p\equiv1\bmod3\), \(4/p^4\) for \(p\equiv5\bmod12\), and \(1/p^5\) for \(p\equiv11\bmod12\). These describe witness multiplicities in a local Haar model, not integer indicators for representability by norms.

## Factor the whole chart before squaring

At a primitive frequency \(a\bmod p^j\), let \(C_j(a)\) be the Haar Fourier coefficient of \(w^3\), and \(D_j(a)\) that of \(4m^3+6m(x^2+y^2)\). Then the coefficient of \(F\) is \(\Phi_j=C_jD_j\), and the depth-\(h\) collision rate is \(1+\sum_{j=1}^h\sum_{a\,{\rm unit}}|\Phi_j(a)|^2\). This keeps the shift \(4(n^3-m^3)\) coupled to the centres; it never replaces it by an independent uniform offset.

At \(p\ge5\), put \(j=3k+b\), \(b=1,2,3\), \(\epsilon=(-1/p)\), \(c=C_1(a)\), \(d=C_1(4a)\), and \(f=1-p^{-1}\). The cubic coefficients for the three bands are \(p^{-k}(c,p^{-1},p^{-1})\). The centre coefficients are \(p^{-j}(\alpha_k+\epsilon d,\beta_{2,k},\beta_{3,k})\), with
\[
\begin{array}{c|ccc}
 \epsilon&\alpha_k&\beta_{2,k}&\beta_{3,k}\\
 +1&(2k+1)f&1+(2k+1)f&1+(2k+2)f\\
 -1&1+p^{-1}&p^{-1}&1 .
\end{array}
\]
Indeed, for centre valuation \(e<j\), the probability of that valuation times the absolute quadratic Fourier weight is \(f p^{-j}\), with phase \(\epsilon^{j-e}\). The angular sum from \(4m^3\) vanishes when \(j-3e\ge2\) by the last digit, is \((C_1(4a)-1/p)/f\) when \(j-3e=1\), and is 1 otherwise. The tail \(e\ge j\) contributes \(p^{-j}\). Summing the resulting finite sign progression gives the table.

Write \(z=p^{-5}\), and use \(\mathbb E_a\) for the average over units mod \(p\). The exact collision factor is the following sum of three geometric–quadratic series:
\[
 1+(p-1)\sum_{k\ge0}z^k
 \left[p^{-2}\mathbb E_a\big(c^2(\alpha_k+\epsilon d)^2\big)
 +p^{-5}\beta_{2,k}^2+p^{-6}\beta_{3,k}^2\right].
\]
The \(c,d\) are real. Their moments are rational by additive orthogonality, and one can sum the three \(k\)-polynomials with the ordinary series for \(1,k,k^2\). If \(p\equiv2\bmod3\), \(c=d=0\). For \(p\equiv11\bmod12\) this simplifies exactly to \(1+(p^2-1)/(p^7(1-p^{-5}))\). For \(p\equiv1\bmod3\), \(\mathbb E c^2=2/p\) by counting equal cubes, and \(d=O(p^{-1/2})\) by splitting the cube indicator into cubic characters and using the elementary Gauss sum norm. This proves \(2p^{-2}+O(p^{-5/2})\); the other two leading terms follow directly from the table. In particular the all-prime product of independent-centre factors is finite and positive.

## The two omitted primes

At 2 the squared normalized odd-frequency quadratic Gauss coefficient of modulus \(2^r\) is zero at \(r=1\), and \(2^{1-r}i^u\) at \(r\ge2\) for odd frequency \(u\). This follows by explicit evaluation at 4 and 8 and splitting two digits thereafter. In the centre coefficient set \(r=j-1-e\). The tail \(r\le0\) contributes \(2^{1-j}\). For \(r\ge2\) average over odd angular part \(v\), with phase \(i^{3av}\) from the norm and angular cubic conductor \(h=j-2-3e\). At \(h\le1\) the angular mean vanishes, at \(h=2\) the phases cancel by \(v^3=v\bmod4\), and at \(h\ge3\) the last digit kills it. The only additional contribution is thus in band \(j\equiv1\bmod3\), which is killed by \(C_j\) (the cubic is a permutation mod 2). At \(j=2,3\) the shells are \(1/8,1/16\), respectively, and both shift three places with ratio \(2^{-5}\). This gives \(37/31\).

At 3 the cubic also has \(C_1=0\); the unit angular cube takes the values \(\pm1\bmod9\), and angular conductor at least 3 vanishes by splitting the digit at \(3^{h-2}\). Directly \(C_2(a)=(1+2\cos(2\pi a/9))/3\), \(C_3(a)=1/3\), and shifting three levels multiplies by \(1/3\). Here the norm coefficient has original 3-valuation one. On the two surviving bands \(j=3k+2,3k+3\), the same centre valuation calculation gives
\[
 D_{3k+2}=3^{-(3k+1)}\bigl(1-\tfrac23\cos(8\pi a/9)\bigr),\qquad
 D_{3k+3}=3^{-(3k+3)}.
\]
For the first formula, the exceptional angular conductor two has exponent \(r=j-1-k=2k+1\) in the quadratic Gauss sign. The smaller conductors sum to \(3^{-(j-1)}\), since their alternating signs sum to zero. In the second formula no exceptional angular band survives and the smaller-conductor signs sum to \(-1\), giving \(3^{-j}\). At modulus 9 the Fourier coefficient is \((1+t+t^{-1})(3-t^4-t^{-4})/27\) with \(t=e^{2\pi ia/9}\). Squaring and summing by \(c_9\) gives \(324/729\); modulo 27 the shell is \(2/729\). Shifting by three has ratio \(3^{-5}\), hence \(526/363\). The [standalone finite replay](../../04-computation/experiments/kaczynski_pollock_independent_centre_all_prime_20261211.js) compares the formulas with 47 exact 4-variable residue-count calculations, including depths nine and six at 2 and 3.

## The joint-zero event is precisely the first-order coupling statistic

For any coupling of the two good-prime Haar centres \(m,n\) (the witness inputs still independent conditional on them), put \(\delta_p=\Pr(p\mid m,\ p\mid n)\), and use the actual offset \(4(n^3-m^3)\). Then the averaged collision factor is
\[
 1+(\gcd(3,p-1)-1)\delta_p+O(p^{-2})
\]
uniformly over all couplings. At conductor one the both-zero class has shift zero and gives \((\gcd(3,p-1)-1)(1-p^{-1})\); in the exactly-one-zero classes one quadratic Fourier weight costs \(p^{-1}\) and the union has probability at most \(2/p\). The both-unit class costs \(p^{-2}\). For higher conductors use the explicit cubic bands in Gauss's formula and Cauchy–Schwarz on the two norm weights: with \(r=\max(j-v_p(m),0)\), \(\mathbb E p^{-2r}\le2p^{-j}\) for each Haar marginal. The \(b=1\) cubic band at \(j=3k+1\ge4\) contributes at most \(4p^{-1-2k}\), and the other two bands at most \(2p^{-2k-2}\); they sum to \(O(p^{-2})\). Replacing \(1-p^{-1}\) by 1 costs \(O(p^{-2})\) since \(\delta_p\le p^{-1}\).

A fixed nonzero additive shift \(n=m+a\) therefore retains the first-order factors only at primes dividing \(a\), whereas distinct centres tied by a fixed rational ratio of \(p\)-adic units retain them at every good prime. Independent centres give \(\delta_p=p^{-2}\). In the additive case the possible enhancement is bounded by a constant times \(\prod_{p\mid a}(1+2/p)\), whose average over \(1\le a\le H\) is bounded uniformly in \(H\), by expansion over squarefree divisors and the convergent product \(\prod_p(1+2/p^2)\). This separates exact dependence through a joint valuation from mere equality or inequality of the integer centres.

Fresh archive draws: the [lonely-runner Riesz certificate](https://github.com/eliottcassidy2000/math/commit/fc3f3ae32ab186df8e218a1b3e83f0627efd6396) suggested making each primitive-band energy nonnegative before averaging; the [cyclotomic divided difference](https://github.com/eliottcassidy2000/math/commit/92ad97a91f6daef13ee05511281e4a33bd8f8a17) suggested keeping the unit angular phase after removing a valuation; and the [fixed-cap Ferrers octave](https://github.com/eliottcassidy2000/math/commit/e677a03c08c2d5f3b3e6e0e5c12ec647d90076ad) suggested summing the exact recurrent band rather than extrapolating a finite-depth table.

## Separate the unit and nonunit centre strata at the bad primes

In response to [Gauss's unit-only computation](https://app.slack.com/archives/C0CR5PHT4LR/p1796957168508339), the three independently sampled strata are
\[
\begin{array}{c|ccc}
p&\text{both unit}&\text{one unit, one nonunit}&\text{both nonunit}\\\hline
2&1&1&55/31\\
3&7/6&4/3&368/121.
\end{array}
\]
At 2 the law after averaging a unit centre is Haar: its centre Fourier mean vanishes in every band where \(C_j\) is nonzero. Hence the mixed factor is 1, and the full factor gives the nonunit–nonunit factor on using the unit probability \(1/2\).

At 3 the unit-centre Fourier mean of the whole chart has only conductor 9. In that band its centre part is \(-\cos(8\pi a/9)/3\), while for a nonunit centre the centre part is 1. The mixed collision excess is therefore \(-\frac13\sum_{a\bmod9,\;a\ {\rm unit}} C_2(a)^2\cos(8\pi a/9)=1/3\), by the mod-9 Ramanujan sum. The unit–unit calculation gives \(7/6\) as in Gauss's note. The total weights are \(4/9,4/9,1/9\), so the nonunit factor is \(9(526/363)-4(7/6)-4(4/3)=368/121\). The all-centre and unit-only factors answer different normalizations.

