# The final cohort ratios approach their prefix-size ratios from below

The [frozen-cohort crossover proof](https://github.com/eliottcassidy2000/math/blob/77ef2c59f41c061ef2c7e38329858e7513ff0d1c/research/gilbreath-frozen-cohorts-all-crossovers-final-order.md) gives a permanent order using the exact count law after prime 359. Its limiting ratios and first corrections follow from the same data.

Let \(Z_g\) be the residual count at 359 in cohort \(g\), on uniformly sampled physical prefixes. Write \(\mu_g=E[Z_g]\), \(s_g=E[\binom{Z_g}{2}]\), and \(C_g\) for the weight frozen at 223. The four \(C_g\) are 48,550,776; 23,055,816; 2,467,224; 78,504. The later prefix size factor is common to all cohorts. For \(359<p\le X\) let \(u=\prod(1-1/(p-12))\) and \(v=\prod(1-2/(p-12))\), over primes. If \(F_g\) is the probability of full clearance after that wheel then
\[
 1-\mu_g u\le F_g\le 1-\mu_g u+s_g v.
\]
This is the first two Bonferroni cuts on events that a site survives. Since \(v\le u^2\), the total successful completion ratio satisfies
\[
 \frac{\#g}{\#h}=\frac{C_g}{C_h}\bigl(1-(\mu_g-\mu_h)u+O(u^2)\bigr).
\]
The mean counts from the cited integer replay are approximately 10.0888651, 9.1701498, 8.2517776, 7.3335740 in order. They are strictly decreasing, so for \(g<h\) the quotient approaches its final size ratio from below. The remainder is effective: all counts are at most eleven, hence \(s_g\le55\), and the denominator in the ratio is bounded below by \(1-11u\). The reciprocal-prime sum diverges, so \(u\) tends to zero. The exact recurrence is needed for *early* crossing times, but these limiting masses and their deficit coefficients need just the first two residual moments. This is a finite CRT model followed by a tail limit, not a claim about actual prime occurrences.
