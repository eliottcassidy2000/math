# Every residue class sees each primitive even triangle-read frequency

2026-12-12. [Gauss's antiperiodic chirp formula](https://github.com/eliottcassidy2000/math/commit/d22595231360c2d3150ffbb571e7ee2e75cdcd6c) gives nonvanishing on one progression and for every positive degree at order four. The progression restriction can be dropped for eventual nonvanishing: for **every primitive root \(\zeta\) of even order \(m\)**, the signed expected histogram \(G_d(\zeta)\) is nonzero for all sufficiently large \(d\), without a congruence restriction. Nothing here gives a deterministic deck obstruction.

## Reciprocal modes add, rather than cancel

Use Gauss's \(r=(d+1)\bmod m\), \(q=\lfloor(d+1)/m\rfloor\), and \(\gamma(a)=\zeta^{-\binom a2}\). If
\[
 H_r(x;Q)=\sum_{k=0}^r {r\brack k}_{Q}x^k
\]
is the Rogers–Szegő polynomial, then the subset formula in the chirp expansion is exactly
\[
 K_{r,a}=\gamma(a)\,H_r(-\zeta^{-a};\zeta).
\]
Indeed the elementary symmetric sum over \(k\)-subsets of the first \(r\) exponents is
\(\zeta^{\binom k2}{r\brack k}_\zeta\), which cancels the \(k\)-dependent quadratic contribution and leaves \(\zeta^{-ak}\).

By symmetry of Gaussian binomial coefficients, \(H_r(x)=x^rH_r(1/x)\). Using \(m\) even and
\(\binom{m-a}{2}-\binom a2=(m-1)(m/2-a)\) gives
\[
 K_{r,m-a}=(-1)^{r+1}\zeta^{a(r-1)}K_{r,a}.
\]
On the other hand \(\zeta^{-a}-1=-\zeta^{-a}(\zeta^a-1)\). The two factors combine to one because \(r\equiv d+1\bmod m\); hence **the two summands in each reciprocal shell are equal**. All noncentral nonzero shells therefore have doubled coefficients. The central shell \(a=m/2\) appears once.

Some shell must be nonzero for every \(r\). If \(r\le m-2\), the degree-\(r\) polynomial \(H_r\) cannot vanish at all \(m-1\) distinct evaluation points \(-\zeta^{-a}\), \(a=1,\ldots,m-1\). For \(r=m-1\), reciprocity in odd degree gives \(H_r(-1)=0\), so all \(m-1\) remaining evaluations cannot vanish either. This argument includes the root of order two directly.

Order the surviving shells by \(|\zeta^a-1|\). There are no equal magnitudes except within reciprocal pairs. Thus there is a single leading shell and its coefficient is nonzero, proving eventual nonvanishing on each progression. This is a finite collection of progressions. For an explicit common bound when \(m\ge4\), every off-leading absolute base is at most \(\cos(\pi/m)\) times the leading one, by the consecutive sine-ratio inequality. Each \(|K_{r,a}|\le2^r\), and a nonzero coefficient has magnitude at least \(2^{-r(\varphi(m)-1)}\) by taking its nonzero integral algebraic norm and bounding its conjugates by \(2^r\). It suffices that
\[
 (m-1)\,2^{(m-1)\varphi(m)}\cos(\pi/m)^d<1.
\]
In contrast, odd-order frequencies in Ramanujan's theorem vanish identically beyond the stated depth.

## Identifying the leading shell in many cases

The unique maximal possible shell is the central one, evaluating \(F_r=H_r(1;\zeta)\). Write \(m=2^s u\), \(u\) odd, and normalize the valuation above 2 by \(v(2)=A=2^{s-1}\) and \(v(1-\zeta^u)=1\). For \(1\le j<m\), \(1-\zeta^j\) is a unit unless \(u\mid j\); otherwise its valuation is \(2^{v_2(j/u)}\). This is the ordinary cyclotomic valuation formula, since the odd-order part has unit-separated reductions and \(1-\xi\) is a uniformizer in the dyadic cyclotomic factor.

The [Rogers–Szegő recurrence](https://homepage.univie.ac.at/johann.cigler/preprints/contqhermite.pdf) gives \(F_0=1,F_1=2,F_{r+1}=2F_r-(1-\zeta^r)F_{r-1}\). Interpret it as the monomer–dimer expansion of a path, with monomer weight 2 and edge \(j\) weight \(-(1-\zeta^j)\). For even \(r\) the unique perfect matching uses odd-indexed edges. Its valuation is the count of odd multiples of \(u\) below \(r\), at most \(A\). Every other matching uses at least two monomers, costing at least \(2A\); hence
\[
 v(F_{2k})=\#\{j<2k:j\text{ odd},\ u\mid j\}.
\]
For odd \(r=2k+1<m\), every one-monomer matching pays at least one from each completed odd/even pair \(((2j-1)u,2ju)\) before the path ends, because it uses odd edges before the monomer and even edges after it. Terms with at least three monomers cost at least \(3A\), so \(v(F_{2k+1})\ge A+\lfloor k/u\rfloor\). If \(k\) is a multiple of \(u\), the two recurrence terms have distinct valuations: \(2F_{2k}\) has valuation \(A+k/u\) and the second term has strictly larger valuation by the odd lower bound and \(v(1-\zeta^{2k})\ge2\) (handle \(k=0\) by \(F_1=2\)). This proves central dominance for even remainders and for odd remainders \(r\equiv1\pmod{2u}\). In particular all dyadic orders have central dominance on every progression. For \(m=2p^j\) with odd prime \(p\), the central mode is also never zero: divisibility of the polynomial \(H_r(1;Q)\) by \(\Phi_{2p^j}(Q)\) would imply divisibility by \(p\) at \(Q=-1\), whereas the recurrence there gives \(H_r(1;-1)=2^{\lceil r/2\rceil}\).

The reciprocal argument is independent of these stronger claims for the central shell: even when that particular coefficient is not controlled, some other shell supplies eventual visibility.
