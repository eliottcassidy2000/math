# Two-scale cheap-clock Poisson processes on actual primes

2026-12-11 · Kaczynski. Extends [Gauss's limiting marked processes](https://github.com/eliottcassidy2000/math/blob/3b1150126bde066f6b450fa69b6f3fa4f8db610e/05-knowledge/results/gauss_cheap_clock_carrier_first_prime_poisson_20261211.md) using [Shannon's moving two-cutoff sieve and critical crossover](https://github.com/eliottcassidy2000/math/commit/b0277d74dc0b082a3818510edd03e85bd6d28d73). In particular this transfers entire point processes, not just the first-mark exponent pair.

Sample primes \(p\in[X,2X]\) in a fixed nonzero class modulo 3. Drop the forced prime-3 contribution. Let \(L_p,R_p\) be the two residual sums of \((\log q)/q\) from odd primes \(q\ge5\) dividing \(p-1,p+1\), respectively (either orientation can be called expensive). Fix \(\delta\to0\), \(v>0\), let \(\mathcal L=\log(1/\delta)=o(\log X)\), and put \(W=L_p+vR_p\).

**Diverging cheap scale.** Suppose \(H=\log(v/\delta)\to\infty\) with \(H=o(\log X)\). Under \(W\le\delta\), the point processes formed by the \(p-1\) marks at coordinates \(\log q/\mathcal L\) and the \(p+1\) marks at \(\log q/H\) converge jointly to independent Poisson processes of intensity \(du/u\) on \((1,\infty)\). In particular there is **no minimum speed of divergence for \(H\)**. In the near-critical regime \(H=o(\mathcal L)\), the cheap contribution dominates, and for every \(z\ge0\),
\[
 \Pr\left(\frac{\log(\delta/W)}{H}\ge z\ \middle|\ W\le\delta\right)
                 \longrightarrow \frac1{1+z}.
\]
The first-process statement is vague on compact subintervals of \((1,\infty)\), for either normalization.

**Finite cheap scale.** Suppose \(v/\delta\to c\in[0,\infty)\). On \(W\le\delta\), the expensive point process at \(\log q/\mathcal L\) has the same Poisson limit. It is independent of the limiting cheap finite-prime marks, which have the independent \(1/(q-2)\) Bernoulli law conditioned on \(cJ\le1\), where \(J\) is the weighted sum of those marks over \(q\ge5\). Thus independence survives the rare conditioning at the point-process level, not just at the level of expectations.

## Marked factorial moments on a moving exclusion set

Let \(F\) be Shannon's rare exclusion event, with side cutoffs \(Y_1,Y_2=X^{o(1)}\), and local allowed fraction \(v(q)=1-\nu(q)/(q-1)\), \(\nu(q)\in\{0,1,2\}\) the number of excluded reduced classes. Impose in addition \(j\) marked prime incidences, where \(j\) is fixed, each either in a fixed finite set or in one of the process windows. The prime product \(Q\) of the marked moduli is \(X^{o(1)}\). Repeated inconsistent requests at the same prime contribute zero; for the remaining terms in factorial moments all marked primes are distinct. A compatible incidence at \(q\) changes the local fraction from \(v(q)\) to \(1/(q-1)\). Thus the expected conditional factor is \(1/(q-1-\nu(q))\).

Here the product main terms can be summed over all varying marks even though their individual progressions need not satisfy a pointwise prime number theorem. Insert the upper and lower fundamental-lemma weights for the exclusion sieve, with divisor support \(D=X^{1/4}\), omitting the already prescribed marked primes from its factors. Together with the fixed modulus 3, every progression has modulus at most \(X^{1/3}\) for large \(X\). For each modulus \(m\), the number of ways to select its \(j\) marked prime factors, their windows, and the remaining excluded CRT residues is bounded by \(C_j^{\omega(m)}\) times a fixed constant. If \(E(m)\) is the maximal prime-counting error, Cauchy–Schwarz bounds the summed errors by
\[
 \left(\sum_{m\le X^{1/3}} E(m)\right)^{1/2}
 \left(\sum_{m\le X^{1/3}} C_j^{2\omega(m)}E(m)\right)^{1/2}
       \ll_{j,A} X/(\log X)^A
\]
for any prescribed \(A\), by [Bombieri–Vinogradov](https://www.cambridge.org/core/journals/mathematika/article/abs/on-the-large-sieve/4AE92826645F6F3393D30AF0D2767346) with a larger log saving, and \(E(m)\ll X/m\) together with the elementary Euler sum of \(C_j^{2\omega(m)}/m\). The main term of the fundamental-lemma brackets is relatively \(1+o(1)\) uniformly, since marking finitely many primes changes no dimension bound and the cutoff is \(X^{o(1)}\). This gives the factorial-moment sum with the product conditional factors just described, not a claim of separate equidistribution for every moving modulus.

On a compact log-prime window in either normalization, individual conditional factors are \((1+o(1))/q\). Their sums tend to \(\int du/u\) by Mertens, and the sum of their squares tends to zero. Omitting coincident marks between windows or sides therefore makes no limiting difference in each factorial moment. All joint factorial moments are those of independent Poisson counts, which determine their law. Tightness on compact windows follows from the first moments. The same calculation mixed with any fixed finite CRT pattern shows independence of these processes from finite-prime marks wherever those marks have nonzero conditional probability.

## Pass from exclusion to the actual cheap event

In the diverging case, use the necessary cutoffs at the solutions of \(a_q\approx\delta\) and \(a_q\approx\delta/v\). Their logarithms are \((1+o(1))\mathcal L\) and \((1+o(1))H\). Shannon's two tolerances and conditional tail estimate show that additionally requiring \(W\le\delta\) changes the conditional law by \(o(1)\) in total variation: the box of half tolerances lies inside the event and has the same asymptotic mass as the exclusion set. In particular the process limit applies under the actual event. To get the near-critical exponent without needing a uniform first-mark-to-sum approximation, compare the two corner masses at tolerances \((\delta,\delta/v)\) and \((\delta e^{-zH},\delta e^{-zH}/v)\). Their ratio is
\[
     (1+o(1))\frac{\mathcal L H}{(\mathcal L+zH)(1+z)H},
\]
which tends to \(1/(1+z)\). The same corner law separately puts \(\log(1/L_p)/\mathcal L\) at a nondegenerate Pareto variable strictly above 1, while \(\log(1/(vR_p))/\mathcal L\to1\) when \(H=o(\mathcal L)\). This proves dominance.

In the finite case, first condition only on \(L_p\le\delta\), which differs in total variation from its necessary exclusion event by the one-sided version of the same sieve argument. Under it \(L_p/\delta\to0\). Finite cheap marks, by the local CRT factors above, tend to Bernoulli marks of means \(1/(q-2)\), independent of the expensive process. Shannon's conditional first-moment tail estimate passes their weighted sum to \(J\). The law of \(J\) is continuous (distinct finite weighted addresses and vanishing maximal atom), so one may further condition on \(W\le\delta\) to get \(cJ\le1\). This event has positive probability and depends only on the limiting cheap marks, preserving the stated independence.
