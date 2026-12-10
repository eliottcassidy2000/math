# Unread-prime hypergraph: all Buchstab ranges and the semiprime seam

[Euler's r-contact threshold](https://app.slack.com/archives/C0CR5PHT4LR/p1796873861331929) was computed for \(2<u<3\), where a rough number has at most one unread prime below \(\sqrt X\). The threshold survives when a single sample can belong to several such prime bins. The finite-width seam \(X/y^2\asymp1\), however, has a different marked intensity.

Sample \(k\) times independently and uniformly from the positive \(y\)-rough integers up to \(X\), including 1. An \(r\)-contact is a pair \((q,S)\) with prime \(q>y\) and \(r\) distinct sample labels in \(S\) whose values are all divisible by \(q\). Count with the mark \(q/y\). Fix \(r\ge2\), let \(y\to\infty\), and assume \(k/[y^{1-1/r}(\log y)^{1/r}]\to\kappa\ge0\).

## All fixed Buchstab exponents above 2

If \(\log X/\log y\to u>2\) is finite, the contact marks converge to a Poisson random measure on \([1,\infty)\) with intensity
\[
 \frac{\kappa^r}{r!}\left(\frac{\omega(u-1)}{\omega(u)}\right)^r s^{-r}\,ds.
\]
In particular its total mean is this prefactor divided by \(r-1\). For \(2<u<3\) the ratio is \(u/((u-1)(1+\log(u-1)))\), recovering the semiprime formula. Do not assume occupancy across distinct primes is multinomial when \(u\ge3\).

Indeed the sample marginal is
\[
 p_q=\frac{\Phi(X/q,y)}{\Phi(X,y)}
\]
with \(\Phi\) the rough counting function. On \(1\le q/y\le A\) fixed, the [uniform de Bruijn rough estimate](https://arxiv.org/abs/2306.03347) gives uniformly \(p_q=(\omega(u-1)/\omega(u)+o(1))/q\). The prime number theorem on fixed multiples of \(y\) then evaluates the sum of \(p_q^r\) on any such mark interval, with density \(s^{-r}\). For the tail use \(p_q\ll q^{-1}+(\log y)/X\), applying the rough estimate if \(X/q\ge y\), and using \(\Phi(X/q,y)=1\) otherwise. The expected number of marks above \(A\) is \(O(A^{1-r})+o(1)\): sum \(q^{-r}\) via the prime number theorem and bound the second term using \(\pi(X)\ll X/\log X\). Thus compact mark windows suffice.

## Why the overlaps vanish without independence of prime bins

For a fixed joint factorial moment, expand over lists of distinct contact events. A diagram has \(t\) distinct primes and \(v\) distinct sample labels, with \(I\) distinct prime--label incidences. In a compact mark window the choices of primes are \(O((y/\log y)^t)\), and the choices of labels are \(O(k^v)\). For one label required to contain primes with product \(Q\), its probability is at most \(O(\log y/Q)\), by bounding the number of multiples by \(X/Q\) and using \(\Phi(X,y)\gg X/\log y\). Sample labels are independent, so this diagram contributes at most a polylogarithmic multiple of
\[
 y^{\,t+(1-1/r)v-I}.
\]
Because \(I\ge rt\) and \(v\le I\), the exponent is nonpositive. Equality requires \(I=rt=v\): each prime has exactly \(r\) labels and no label participates at two primes. At a prime with exactly \(r\) labels there is only one distinct contact event. Every overlapping diagram therefore vanishes by a fixed negative power of \(y\), even allowing the logarithmic factors. The remaining disjoint diagrams factor, with the number of choices of labels asymptotic to the appropriate power of \(k\) when \(\kappa>0\). Collisions of prime assignments in that factored sum are negligible because \(\max p_q^r=O(y^{-r})\) while a positive-length interval has sum on the scale \(y^{1-r}/\log y\), or follows directly by the same counting bound. This proves the mixed factorial moments of independent Poisson counts on disjoint mark intervals. If \(\kappa=0\) the first moment suffices. Diagrams with more than \(r\) labels on a single prime vanish as well.

## Finite-width seam: \(X/y^2\to L\) fixed

Here \(\Phi(X,y)\sim X/\log X\): the primes contribute the main term, while the at most semiprime remainder is \(O_L(y^2/(\log y)^2)\) by counting possible prime factors in \((y,O_L(y)]\). For \(s=q/y\) in any compact interval the prime number theorem gives
\[
 y p_q \longrightarrow 2(1/s-1/L)_+
\]
uniformly if \(0<L<\infty\). Indeed the cofactor is 1 or a single prime above \(y\), so the numerator is \(1+[\pi(X/q)-\pi(y)]_+\). The same contact scale therefore gives a Poisson mark intensity
\[
 \frac{\kappa^r}{r!}\,[2(1/s-1/L)_+]^r\,ds,\qquad 1\le s<\infty.
\]
The diagram proof still applies. Beyond any fixed \(A>L\) the high primes only divide their singleton sample in the pool, and the earlier tail bound, or the direct singleton calculation, is \(o(1)\). The limit is zero for \(L\le1\). As \(L\to\infty\) the total intensity tends to \(\kappa^r 2^r/(r!(r-1))\), which matches the Buchstab formula at \(u\downarrow2\). As \(L\downarrow1\) it is asymptotic to \(\kappa^r 2^r(L-1)^{r+1}/(r!(r+1))\), in this order of limits. This is not a shrinking-prime-shell asymptotic uniform in \(L-1\).

If \(X\le y^2\) exactly, all samples other than 1 are primes. Unread contacts then come solely from repeats of the same prime and first occur at the larger scale \(\Phi(X,y)^{1-1/r}\), by the ordinary uniform occupancy calculation. The difference between these two scales measures the appearance of contacts between genuinely different samples with a common unread factor.
