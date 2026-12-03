# How much growing ABC memory costs at a prime cutoff

Let \(D(t)=4\pi_{\rm split}(t)-\pi_{\rm nonsplit}(t)\) for eligible primes \(p\equiv1\pmod5\), with split defined by \(p\mid F_{(p-1)/5}\). Treat each split prime as four positive units and each nonsplit prime as one negative unit. For a matching of these units, write \(C(t)\) for the number of edges crossing the norm cutoff \(t\). The [inherited sorted transport theorem](../growing_abc_prime_repair_20261203/TRANSPORT.md) gives the simultaneous minimum \(|D(t)|\) and identifies the convergence abscissa of the corresponding cost with the rightmost zero abscissa of this Hecke factor.

## Actual cell excess

Fix a memory length \(m\). The observation is the incoming ABC population triple modulo five and the next \(m\) letters. Denote its phase intervals by \(I\) and their signed prefix counts by \(D_I(t)\). Chebotarev–Beatty equidistribution gives infinitely many of both signs in every such fixed interval. Matching sorted units separately inside each cell therefore realizes the simultaneous minimum
\[
 C_m(t)=\sum_I|D_I(t)|=|D(t)|+2\min\left(\sum_I(D_I(t))_+,\sum_I(-D_I(t))_+\right).
\]
All quantities count individual units, including the four copies at a split prime. Refining a cell with child values \(d_i\) adds exactly \(2\min(\sum (d_i)_+,\sum(-d_i)_+)\) crossings. Equality requires agreement in sign among its nonzero children. This quantifies the information lost by imposing more memory. The decomposition at fixed \(m\) also applies to a cutoff-dependent partition as a bound for matchings respecting that partition on all edges; a matching which changes its rules over time must instead be checked edge by edge. [ABC interval and density proofs](../growing_abc_prime_repair_20261203/ABC.md)

**FINITE-EXACT.** At \(t=10^6\) the globally sorted minimum is 28. With the incoming counters observed, the following are the optimal counts over complete matchings at each indicated fixed memory. The cutoff contains 19,617 eligible primes and 3,929 split primes.

| Extra ABC letters | 0 | 1 | 5 | 21 | 55 | 144 |
|---|---:|---:|---:|---:|---:|---:|
| Occupied records | 10 | 15 | 35 | 115 | 285 | 730 |
| Minimum crossing units | 568 | 760 | 1,388 | 2,232 | 3,666 | 5,886 |

## A lower bound for every sufficiently long common-memory matching

**PROVED unconditionally using the upper-bound sieve.** Fix \(0<\mu<1\) and \(c_0>0\). Consider any complete prime-unit matching whose sufficiently large edges agree on at least \(c_0P^\mu\) ABC letters and the prefix counters, with \(P\) the larger endpoint. For every sufficiently large \(X\),
\[
     \int_X^{2X}C(t)\,dt\ \gg_{\mu,c_0}\ X^{1+\mu}.
\]
A fixed positive proportion of the split primes between \(5X/4\) and \(7X/4\) have **no eligible partner at all** within \(cX^\mu\log X\) sharing the required record. Thus, for every such matching, its cost \(E^{\rm mem}_\sigma=\sigma\int_2^\infty C(t)t^{-1-\sigma}\,dt\) diverges for \(0<\sigma\le\mu\). At \(\sigma=\mu+\tau\) it is \(\gg_{\mu,c_0}1/\tau\) as \(\tau\downarrow0\), allowing infinite values. In particular memory exponent above one half cannot prove convergence throughout the desired strip by directly bounding the cost of that matching. At exactly one half the necessary growth of its endpoint cost is faster than logarithmic. This lower bound permits shorter memories.

**Proof.** Put \(m=\lfloor c_0 (5X/4)^\mu\rfloor\) and \(\alpha=(3-\sqrt5)/2\). For \(p\) in the indicated interior interval and any nearby partner \(q\), equality of the length-\(m\) record forces \(\|(p-q)\alpha\|\le 6/(m+2)\) by the [phase-cell upper width](../growing_abc_prime_repair_20261203/ABC.md). We bound prime pairs for all such absolute differences \(1\le h\le H=mK\).

For even \(h\le X\), the number of pairs of primes spaced by \(h\) with smaller endpoint in \([X/2,3X]\) is
\[
 \ll \frac{X}{\log^2 X}\prod_{\substack{r\mid h\\r>2\text{ prime}}}\left(1+\frac1{r-2}\right)
\]
uniformly in \(h\). Odd gaps cannot occur here. For uniformity, use Selberg's upper bound with level \(D=X^{1/10}\), sieving primes up to \(y=D^{1/20}\), and \(\nu(r)\) residue classes excluded, one if \(r\mid h\) and two otherwise. The sieve remainder is \(O(\sum_{d\le D}6^{\omega(d)})=O(D^4)\) by CRT. The sieve denominator is bounded below by a constant times \(\prod_{r\le y}(1-\nu(r)/r)^{-1}\): normalize its full divisor expansion as independent Bernoulli choices of primes with inclusion probabilities \(\nu(r)/r\). The expected log of the chosen product is at most \(2\log y+O(1)\); Markov leaves at least half the mass at divisors below \(\sqrt D\). Mertens' bound applied to the remaining product yields the displayed estimate. This argument exhibits uniformity when the gap itself grows. [Koukoulopoulos, *The Distribution of Prime Numbers*, Theorem 21.1](https://dms.umontreal.ca/~koukoulo/documents/publications/primes.pdf#page=227)

For each positive integer \(d\), form the planar lattice of points \((h/H,m(h\alpha-j))\) with \(h\in d\mathbb Z,j\in\mathbb Z\). Its covolume is \(d/K\). Its shortest vector has length \(\lambda\gg K^{-1/2}\) for \(K\ge1\): for nonzero \(h\) the product of its coordinate magnitudes is at least \((m/H)|h|\|h\alpha\|\ge1/(3K)\) by the quadratic norm bound, and a nonzero vertical vector has length at least \(m\). The desired gaps divisible by \(d\) give lattice points in the fixed rectangle \([0,1]\times[-6,6]\). If it has a nonzero such point then \(\lambda\ll1\). The parallel lattice lines in the direction of a primitive shortest vector have spacing \(d/(K\lambda)\); each line contributes \(O(1+1/\lambda)\) points. Multiplying by the line count gives
\[
 \#\{h\le H:d\mid h,\ \|h\alpha\|\le6/(m+2)\}
       \ll 1+\sqrt K+K/d .
\]

Primes dividing \(h\) above \(z=\log^2 X\) contribute a bounded multiplicative factor to the gap sieve, since \(h\le X\) has \(O(\log X)\) distinct prime factors. Expand the rest of the gap product using squarefree divisors composed of primes \(2<r\le z\), with multiplicative weights \(g(r)=1/(r-2)\). The unrestricted sum of these weights is \(O(\log z)=O(\log\log X)\) by Mertens, and \(\sum g(d)/d=O(1)\) by absolute convergence of the Euler product. Hence the sum of the gap factors over admissible gaps is
\[
                    O\big(K+(1+\sqrt K)\log\log X\big).
\]
Take \(K=c\log X\) for a sufficiently small fixed \(c>0\). The total number of candidate prime pairs is then at most \((C c+o(1))X/\log X\), while interior split primes have count asymptotic to \(X/(40\log X)\) by Chebotarev. Each pair can protect at most two such primes. Choose \(c\) small enough to leave at least half the interior split primes unprotected. Each of their four matched units must cross a segment of length \(H\) inside the band, since \(H=o(X)\). Integrating the edge counts yields the claimed lower bound. Summing over dyadic bands proves the cost bounds.

## An exact fifth-power readout has an ill-conditioned inverse

**PROVED for exact real readouts.** An increment of the genuine golden smoothed remainder between consecutive positive fifth powers \(a<b\) uniquely determines *all* its split bits at eligible primes below \(b\). Here the datum means its exact real value, rather than a half-plane bound on its size. Write \(K_y(n)=(1/n-1/y)_+\). Relative to declaring every eligible prime nonsplit, switching prime \(p\) to split changes the increment by
\[
 c_p\log p,\qquad c_p=5\sum_{\substack{p^k<b\\5\nmid k}}
                    \big(K_b(p^k)-K_a(p^k)\big).
\]
The signed prime-power trace difference follows directly from the identity and nonidentity fifth-order translations. The centering constant cancels from the increment; the ineligible local factors are known. Each \(c_p\) is a strictly positive rational, including for \(p<a\) since its first-power kernel increases. A coincidence between two bit vectors would give a rational linear relation between logarithms of distinct primes. Clearing denominators and using unique factorization forces each bit to agree. This recovers any cutoff count in principle. It gives no small bound on that count. [Golden prime-power sampling convention](../growing_abc_prime_repair_20261203/HOLTZ.md)

**FINITE-EXACT arithmetic with interval readout.** The increment from 32 to 243 distinguishes all 4,096 bit vectors on the twelve eligible primes. After subtracting the all-nonsplit baseline, an independently computed actual value, using direct reduction of the quintic, recovers 211 as the sole split prime.

**PROVED stability obstruction on genuine prime supports, with hypothetical local assignments.** For any \(0<\mu<3/10\) there are arbitrarily large consecutive fifth powers \(a,b\), \(a\asymp X\), and two assignments with the same counts of every length-\(\lfloor X^\mu\rfloor\) ABC record at both endpoints. Their interior signed cutoff counts differ by \(\gg X^{1/2+\epsilon}\) for any fixed \(0<\epsilon<\min(3/10-\mu,1/5)\), although their two increments differ by \(o(X^{-1/2})\). The two assignments have true prime locations and obey every pointwise power rule for allowed local Frobenius elements. Their global arithmetic reciprocity is not asserted.

To see this, sum eligible primes in \([X,2X]\) and use the prime number theorem in the fixed progression. At most \(O(X^{1/5})\) fifth intervals meet this band, each of width \(O(X^{4/5})\). At least one contains \(\gg X^{4/5}/\log X\) eligible primes. There are only \(5(m+2)\) phase records, hence one contains \(\gg X^{4/5-\mu}/\log X\) of them. Select \(k=\lfloor X^{1/2+\epsilon}\rfloor\) early and \(k\) late primes in that same record. Declare the early ones split in one assignment and the late ones split in the other, using the opposite nonsplit assignments and identical choices everywhere else. The endpoint cell counts agree. Between the groups the signed prefix counts differ by \(5k\). Moreover at least one assignment has an absolute prefix of size \(\ge 5k/2\) at that cut. Each changed prime exceeds \(a\) and has square exceeding \(b\), so the absolute change in the fifth increment is \(O(k(b-a)\log X/X^2)=O(X^{-7/10+\epsilon}\log X)\). All earlier increments agree exactly. This is a finite observation counterexample, not two new number fields or an off-line Hecke zero.

In the actual eligible-prime support of \((13^5,14^5)\), the largest 21-letter record has 46 primes. Choosing eleven early and eleven late ones produces prefix discrepancy 55 between the two hypothetical assignments. Their increment difference is between 0.000438980 and 0.000438982. This calculation uses all eligible prime locations with the record, including their true norms.

Run `python3 -B -O abc_crossings.py`. The crossing census uses all eligible primes up to a million and Fibonacci doubling. The independent fifth-increment decoder uses all candidate bit vectors below 243, the reduced quintic at each prime, and Python-FLINT ball arithmetic.

## Small changes in every normalized sample with large interior discrepancies

**PROVED for synthetic colors on the actual eligible primes.** Fix \(0<\mu<3/10\) and \(\epsilon>0\) with \(\mu+2\epsilon<3/10\). Set \(m=\lfloor X^\mu\rfloor\) and \(k=\lfloor X^{1/2+\epsilon}\rfloor\). There are arbitrarily large shells with a same-record exchange of \(k\) early and \(k\) late primes for which
\[
 \sup_{j\ge1}|\delta B_j|=o(1),\qquad
 \max_t|\delta D(t)|=5k .
\]
Here \(B_j=\Delta_j/[2(A^{-1/2}-B^{-1/2})]-1\) on each fifth interval \([A,B]\). At every fifth endpoint, the colors in each length-\(m\) record have identical counts in the two assignments. This holds for that fixed length and every shorter length. A later, finer record can separate primes that currently lie in the same record.

**Proof.** Take the interval \([a,b]\) and large leaf of size \(M\gg X^{4/5-\mu}/\log X\) from the preceding argument. Partition its ordered primes into consecutive groups of \(20k\), discarding a terminal remainder. Since \(M/k\to\infty\) and their spans sum to at most \(b-a\), some group has diameter
\[
 \ell\ll k(b-a)/M\ll X^{1/2+\epsilon+\mu}\log X.
\]
Choose \(k\) primes among its first \(10k\) and \(k\) among its last \(10k\), and pair them in increasing order. Exchange the two sets of colors. All changed primes belong to this single record, all earlier samples agree, and the cutoff between the two halves sees discrepancy \(5k\).

On the changed cell each first-power gain, apart from the constant factor 5, is \(f(p)=(1/p-1/b)\log p\). No square of a changed prime lies in this cell. As \(|f'(p)|\ll \log X/X^2\), the raw sample changes by \(O(k\ell\log X/X^2)\). Its normalizing denominator is \(\asymp X^{-7/10}\). Thus \(|\delta B_j|\ll X^{-3/10+2\epsilon+\mu}\log^2X=o(1)\) here.

On every later cell \([A,B]\) the first powers have already entered. Their normalized contribution is exactly proportional to
\[
 \frac{A^{-1}-B^{-1}}{2(A^{-1/2}-B^{-1/2})}
                  \sum_{(p,q)}(\log p-\log q)
 =\frac{A^{-1/2}+B^{-1/2}}2\sum_{(p,q)}(\log p-\log q).
\]
This is \(O(k\ell/(X\sqrt A))\) uniformly. Higher powers can contribute only for \(A\gg X^2\). Each contributes a kernel difference between zero and \(A^{-1}-B^{-1}\), including after it enters. Each prime has \(O(\log B/\log X)\) relevant powers. Their total normalized contribution is \(O(k\log B/\sqrt A)\), uniformly \(O(k\log X/X)=o(1)\) in this range. Each fixed exchange consequently has \(\delta B_j\to0\) as \(j\to\infty\), even counting all its prime powers.

**A single synthetic coloring with small samples at every sufficiently large scale.** There is one assignment of local colors for which \(B_j\to0\) and \(D(t)\gg t^{1/2+\epsilon}\) at infinitely many cutoffs. This uses the same genuine prime support, retains the ineligible primes' actual local factors, and obeys the allowed power rule at every eligible prime.

Start with a baseline having exactly one split prime per successive quintet of eligible primes. Its prime count satisfies \(|D_0(t)|\le4\). By partial summation its signed first-power log sum is \(O(\log t)\). Its eligible squares have the same first-power colors at their bases, so their signed log sum is \(O(\log t)\) as well. The actual primes \(p\equiv4\bmod5\) contribute \(4\log p\) at the square, giving \(\sqrt t+o(\sqrt t)\) by the prime number theorem in this fixed progression. The other two ineligible classes contribute zero at the square. Powers \(r\ge3\) contribute \(O(t^{1/3}\log^2t)\) in total by the bounded character values. Thus the baseline prime-power sum satisfies \(\Psi_0(t)/\sqrt t\to1\), which gives \(B_{0,j}\to0\) by weighted averaging on each cell.

Choose very widely separated shells so that the above bound for the supremum change from shell \(i\) is at most \(2^{-i}\), and no quintet meets two active groups. Arrange the baseline by giving a quintet's split position first to a selected late-half point if present, then to a point outside the early half if possible. Of the \(10k\) tagged late-half points at least \(2k\) become split, since a quintet contains at most five of them. An early-half point can become split only in a quintet consisting entirely of early-half points. Thus at least \(8k\) of the \(10k\) early-half points remain nonsplit. Flip \(k\) such early points to split and \(k\) late split points to nonsplit in each shell. Every completed group restores its signed total. Between both halves the new signed count is at least \(5k-4\).

For each fixed group, its change in \(B_j\) tends to zero as \(j\to\infty\). The summable bounds \(2^{-i}\) justify passage to the limit over all groups, proving that the modified sequence also satisfies \(B_j\to0\). The growing lengths \(m_i\) certify each exchange in its own shell. Histograms that include older shells at a newly increased length can detect past exchanges. This sparse construction proves a pointwise discrepancy along a subsequence. The frequency and widths of the spikes would also enter any conclusion on the integral of \(|D|\). The constructed assignments do not establish the same spikes for the golden Hecke character.
