# Deep prime parity markers from many choices of one modulus

Let $p_0=3,p_1=5,\ldots$, $g_i=(p_{i+1}-p_i)/2$, $A(d,i)=(D^dg)_i$ with $Du_i=|u_{i+1}-u_i|$. A cut contains all row-$d$ entries supported inside the specified block of gaps. Write $L_N=\log N$, $\ell_N=\log L_N$.

## Results on actual primes

**PROVED using the cited analytic inputs, including a preprint.** For every sufficiently small fixed $\epsilon>0$ there is $c_\epsilon>0$ such that the following hold for all sufficiently large $N$. Use the depth
$$
 B=\left\lfloor\exp(c_\epsilon L_N/\ell_N)\right\rfloor .
$$

1. In **every** block of $w\ge N^{17/30+\epsilon}$ among the first $N$ gaps, every cut $0\le d\le B$ contains both parities. For **every** shift $1\le P\le B$ some pair of gap bits $P$ apart in that block disagrees. Moreover the prime signs $\chi_4(p_i)$ in the block need at least $w^{1-\epsilon}$ individual edits to agree with any sign template of period $\le B$.
2. The same assertions at width $w=\lceil N^{2/15+\epsilon}\rceil$ hold for every block containing a source index $s$, except for $O_\epsilon(N\exp(-c_\epsilon L_N^{1/4}))$ indices. Consequently every block of at least $\delta N$ gaps, for fixed $\delta>0$, contains $\gg_{\delta,\epsilon}N^{13/15-\epsilon}$ **disjoint** subblocks giving all these markers simultaneously. In particular each short shift has at least this many gap mismatches there.
3. On every block of at least $\delta N$ gaps and every $0\le d\le B$, the cut gcd is **odd and at most $N^{2/15+\epsilon}$**. Thus no strip on that cut filling the block can use only $\{0,h\}$ for even $h$ or for $h>N^{2/15+\epsilon}$. The same restriction holds for a zero-payment plateau filling the block from that cut, without any ceiling on the other entries.

The new feature is the depth $\exp(c\log N/\log\log N)$ on **moving** short windows. It improves the $\exp(c(\log N)^{1/3}/(\log\log N)^{4/3})$ depth in [the two-quarter discrepancy argument](GILBREATH-STAIRCASE-COLLATZ.md) and uses the window exponents of [the shallow all-moduli theorem](GILBREATH-ARITHMETIC-TURNS.md). The latter still gives the stronger gcd **one** through $c\log\log N$. The [fixed-ratio mismatch argument](GILBREATH-LOG-MISMATCH.md) reaches much larger shifts on its own long bands. Neither the sign-edit count nor that argument alone gives the disjoint gap-mismatch count here.

The mechanism is to center a signed quarter difference by an *arbitrary* mean. Its principal coefficient is independent of the mean. For a nontrivial character, summing over a quarter costs roughly the square root of its conductor. We can choose the modulus among products of many medium-sized primes, so each individual large conductor is unlikely to divide it. One modulus works for every mean. A short Dirichlet polynomial handles zeros very near one, where a fixed power loss in the size of this modulus would be fatal.

## The quarter test

Put $L=\log X,\ \ell=\log L$. Fix $0<\eta<1/100$ and take $v=1$ or $2$ with
$$
 H=\lfloor X^{1-13v/30+\eta}\rfloor,\qquad
 \theta=10^{-15}\eta,\qquad Q=X^\theta,\qquad T=X^{1+4\theta}/H.
$$
All implied constants may depend on $\eta$. Let $M$ be a squarefree product of $r$ primes equal to $3\bmod 4$, with $q=4M\le Q$. On residues modulo $q$ set
$$
 h_M=1_{[1,M]}-1_{[2M+1,3M]},\qquad
 F_a=(\chi_4-a)h_M,\quad |a|\le1.
$$
For a character $\psi\bmod q$ let $C_a(\psi)=\sum_{b\bmod q} F_a(b)\overline{\psi(b)}$. On the units, translation by $2M$ changes both signs $\chi_4,h_M$. Hence
$$
 C_a(\mathbf1)=2^r,\qquad C_a(\chi_4)=-a2^r
 \tag{1}
$$
where $\chi_4$ in this formula is induced to modulus $q$. Indeed the first quarter has signed sum
$\sum_{d\mid M}\mu(d)\chi_4(d)\sum_{b\le M/d}\chi_4(b)=2^{r-1}$
by the parity of the number of prime factors of $M/d$.

Each other character has primitive conductor $f=m$ or $4m$ for some $1<m\mid M$. Its coefficient satisfies
$$
 \sup_{|a|\le1}|C_a(\psi)|/2^r\ll\sqrt m\log(2m). \tag{2}
$$
For $f=m$ the $a$ part cancels and the remaining quarter sum is of a primitive character modulo $4m$ times the indicator of coprimality with $M/m$. For $f=4m$ the $\chi_4$ part cancels and the remaining sum has the same description. Expand the indicator by inclusion-exclusion, costing at most $2^{r-\omega(m)}$ incomplete sums. For a primitive character modulo $4m$ the bound $O(\sqrt m\log(2m))$ follows by completing the interval modulo $4m$. The finite Fourier coefficients have modulus at most $\sqrt{4m}$ by the primitive Gauss sum identity, the zero coefficient vanishes and the remaining geometric sums divided by $4m$ have total magnitude $O(\log(2m))$.

Choose
$$
 r=\lfloor\theta L/(20\ell)\rfloor
$$
and select $r$ distinct primes uniformly without replacement from those equal to $3\bmod4$ in $[L^8,2L^8]$. There are $\gg L^8/\ell$ by the prime number theorem in this fixed progression. Then $q\le Q$ eventually. For any $m>1$ the probability of $m\mid M$ is zero unless $m$ is squarefree and supported on that pool. Otherwise it is at most $(C L^{-7})^{\omega(m)}\le m^{-3/4}$. A given primitive character induces at most one character for each $q$. Thus, treating its coefficient as zero if absent, its expected supremum in (2) is $O(m^{-1/5})$. This saving holds before any hypotheses about where the zeros of its $L$-function lie.

## A density estimate close to one

Here is a deliberately weak bound sufficient to pay for the surviving conductors. Count zeros with multiplicity, across all primitive characters with $f\le Q$, including zeta, up to $|\gamma|\le T$.

**Lemma.** For $\lambda=10^{-8}$ and $0\le b\le b_0=\lambda/100$,
$$
 \#\{\rho=\beta+i\gamma:\beta\ge1-b\}\ll L^8 X^{b/5}. \tag{3}
$$

We give details because a density slope suitable for averaging over intervals can be too large for this absolute sum. By [Ford, *Vinogradov's integral and bounds for the Riemann zeta function*, Theorem 1](https://www.ford126.web.illinois.edu/wwwpapers/zetabd.pdf#page=1), for **any** character $\xi$ modulo $k$,
$$
 |L(1-\lambda+it,\xi)|\ll_\lambda
 k^\lambda(2+|t|)^{4.45\lambda^{3/2}}\log(3+|t|).
 \tag{4}
$$
Use the Hurwitz formula $k^{-s}\sum_{a=1}^k\xi(a)\zeta(s,a/k)$, summing the removed first terms by $\sum_{a\le k}a^{\lambda-1}$. At bounded height the subtracted Hurwitz function is bounded on this line by compactness, since its argument after subtraction is in $[1,2]$. We use (4) also for products of two characters with $k\le Q^2$.

Put $U=X^{1/20}$, $Y=X^{1/10}$, and $a(n)=\sum_{u\mid n,\ u\le U}\mu(u)$. Omit the $O(L^3)$ zeta zeros at $|\gamma|\le L^2$ for the moment. For all the other zeros in (3) of a primitive $\psi$,
$$
 \left|\sum_{n>U} a(n)\psi(n)n^{-\rho}e^{-n/Y}\right|\ge 1/2. \tag{5}
$$
Indeed insert the Mellin integral of the exponential into the full sum. The integrand is
$$
 \Gamma(s)Y^s L(\rho+s,\psi)\sum_{u\le U}\mu(u)\psi(u)u^{-\rho-s}.
$$
Shift from $\Re s=2$ to $\Re s=1-\lambda-\beta$. The pole at zero is canceled. For zeta the pole at $1-\rho$ has exponentially small residue by the height restriction. On the new line (4) bounds the integral by
$$
 \ll_\lambda L\,Y^{-\lambda+b}U^\lambda Q^\lambda X^{4.45\lambda^{3/2}}
 \ll X^{-\lambda/30}.
$$
Here $T\le X$, and the integral tails converge by gamma decay. The terms up to $U$ sum to $e^{-1/Y}$. This proves (5).

To bound the number $R$ of such zeros, let $w$ be smooth, zero below $1/2$, one above $1$, and between zero and one. The fixed vector $a(n)e^{-n/(2Y)}/\sqrt n$ has squared norm $O(L^4)$, using $\tau(n)^2\le\tau_4(n)$ and summing over four factors. Its scalar products, up to conjugation, with the vectors
$$
 v_\rho(n)=w(n/U)e^{-n/(2Y)}\psi(n)n^{1/2-\rho}
$$
give the sums in (5), because $a(n)=0$ for $1<n\le U$.

In their Gram matrix take two zeros belonging to $\psi,\psi'$. Use Mellin inversion with $W(x)=w(x/U)^2 e^{-x/Y}$. Its transform satisfies, for $-\lambda\le a\le2b_0$ and any fixed $A$,
$$
 |\widehat W(a+it)|\ll_{A,\lambda} L\max(U^a,Y^a)(1+|t|)^{-A}
$$
by integrating by parts in $\log x$. The Dirichlet series in this integral is
$L(s+\rho+\overline{\rho'}-1,\psi\overline{\psi'})$.
Shift to $\Re s=2-\lambda-\beta-\beta'$, keeping the line for the $L$-function at $1-\lambda$. The shifted integral is
$$
 \ll L^2 U^{-\lambda+2b} Q^{2\lambda} X^{4.45\lambda^{3/2}}
 \ll X^{-\lambda/30}.
$$
The shifts here can first be made at finite height and then extended by rapid decay and polynomial growth in the fixed strip. A pole occurs only for $\psi=\psi'$ by primitivity. Its residue has modulus at most $O(L Y^{2b}(1+|\gamma-\gamma'|)^{-2})$. The row sum of these pole bounds is $O(L^2Y^{2b})$ by the [unit-height zero count](https://arxiv.org/pdf/2108.10878#page=10). The Gram norm is bounded by the largest absolute row sum, so (5) gives
$$
 R/4\ll L^4\left(L^2Y^{2b}+R X^{-\lambda/30}\right).
$$
Absorb the last term and restore the omitted zeta zeros. This proves (3).

## Selecting one modulus and transferring to primes

For zeros with $\beta\ge1-b_0$, (3) implies that the sum of $X^{\beta-1}$ over all the primitive conductors considered is $O(L^8)$, by grouping $j\le(1-\beta)L<j+1$. A last partial group uses (3) at $b_0$. The part with $j\ge L^{3/10}$ is $O(\exp(-c L^{3/10}))$. At lower $j$ all conductors $f\le\exp(L^{1/3})$ are ruled out by the zero-free region **except** at most one real exceptional character by Page. This uses the [Vinogradov–Korobov region](https://arxiv.org/pdf/2108.10878#page=5) and [Harper, Zeros Result 1(ii)](https://arxiv.org/pdf/1208.5992#page=8) exactly as in [the earlier conductor split](GILBREATH-ARITHMETIC-TURNS.md). The exceptional conductor, if present, cannot be $1$ or $4$ for large $X$. Its chance of dividing $4M$ is $o(1)$ by the prime pool restriction. Discard such choices. For $f>\exp(L^{1/3})$, the expected coefficient saving from (2) absorbs all polynomial log losses. It follows that we can fix **one** $M$, independent of spatial start, with
$$
 \sum_{\psi\bmod q} \frac{\sup_{|a|\le1}|C_a(\psi)|}{2^r}
 \sum_{\substack{\rho\ \text{of }\psi\\|\gamma|\le T,\ \beta\ge1-b_0}}
 X^{\beta-1}\ll \exp(-c L^{3/10}). \tag{6}
$$
Only nontrivial zeros are counted. Inducing a character adds no zeros in the open strip.

For $\beta<1-b_0$, the [joint density calculation (2)](GILBREATH-ARITHMETIC-TURNS.md) gives
$$
 \sum_{f\le Q}\sum_{\psi\bmod f}^{*}
 \sum_{\substack{|\gamma|\le T\\\beta<1-b_0}} X^{v(\beta-1)}
 \ll X^{-\eta b_0/2}. \tag{7}
$$
For the parameters used here, $Q^2T\le X^{13v/30-0.99\eta}$ eventually. In $0.55\le\sigma\le4/5$, the $T$-smooth case of [Chen–Gupta–Li, Theorem 1.2, v2](https://arxiv.org/pdf/2507.08296v2#page=3) (CITED preprint) costs $Q(QT)^{30(1-\sigma)/13+o(1)}$ in total since $Q<T$. At $\sigma\ge4/5$ [Jutila, Theorem 1, (1.8)](https://journals.msp.org/mscand/article/download/1943/1942/1974#page=2) costs $\ll(Q^2T)^{2.1(1-\sigma)}$ jointly. Both bounds are $\ll X^{(v-\eta)(1-\sigma)}$. Sum unit strips in $(1-\beta)L$ starting at $b_0L$, using $O(Q^2TL)$ zeros below $0.55+1/L$. This proves (7).

For integer $X\le y\le 2X$ put $I=(y,y+H]$. We claim that simultaneously for $|a|\le1$,
$$
 \sum_{p\in I}(\chi_4(p)-a)h_M(p)\log p
   =\frac{H\,2^r}{\varphi(q)}(1+o(1)). \tag{8}
$$
This holds for every $y$ if $v=1$, and for all but $O(X\exp(-cL^{1/4}))$ starts if $v=2$.

Indeed use the [explicit formula before (4.2)](https://arxiv.org/pdf/2108.10878#page=9) on the reduced classes modulo $q$, subtracting at the two endpoints with the same $T$. Constants cancel, and exceptional zeros may be kept with all other zeros. By (1) the principal main term is as displayed. Truncation costs $O(q(X/T+1)L^2)$ and the total prime power correction costs $O((H/\sqrt X+1)L^2)$ by counting possible bases for each exponent. Both are negligible even after normalization by $\varphi(q)/(H2^r)$. The normalized zero terms have coefficients $C_a(\psi)/2^r$ multiplying
$$
 U_\rho(y)=H^{-1}\int_y^{y+H}u^{\rho-1}\,du .
$$
The near part is handled by (6). For $v=1$ the rest is negligible by (7) and $|C_a|/2^r\le2Q$. For $v=2$ use the mean square estimate [proved by Jensen and the integral kernel bound](GILBREATH-ARITHMETIC-TURNS.md)
$$
 \frac1X\sum_y\left|\sum_{\rho\ \mathrm{far\ for}\ \psi} U_\rho(y)\right|^2
 \ll L^2\sum_{\rho\ \mathrm{far\ for}\ \psi} X^{2(\beta-1)} .
$$
Here “far” means exactly the zeros of (7) for this character. Take absolute values **after** the sum of zeros for each character, multiply by the supremum of its coefficient and use Cauchy–Schwarz. The squared mean bound for this majorant is $\ll L^2 Q^3 X^{-\eta b_0/2}$, a power saving by the choice of $\theta$. Markov proves (8).

## What the signs, gaps and integer heights inherit

If the prime signs on $I$ agree up to $E$ edits with a word of period $P$, choose $a$ to be its period mean. Every contiguous subblock of that template has centered sum $O(P)$. Weighting by the monotone $\log p$ costs $O(L)$ by summation by parts. There are $O(H/q)$ constant nonzero pieces of $h_M$ in $I$, each with contiguous prime indices. Consequently (8) forces
$$
 H2^r/q\ll L\big(PH/q+E\big).
$$
For $P\le2^{r/2}$ this gives $E\gg H2^r/(qL)$. One can use the same conclusion on any longer prime-value interval inside $[X,2X]$ in the uniform case by taking disjoint windows of length $H$ and restricting the proposed template to each.

Here are the rank details. Take $\eta<\epsilon/10$. For assertion 1 let $p$ be the last prime of the block and $X=p/2$. The interval ending at $p$ of physical length $w$ lies inside its support and in $[X,2X]$ since consecutive odd primes are at least two apart. It contains $\gg w/H$ complete test windows. We have $p\ll N\log N$, $p\ge2w$ and $q\le X^\theta$, so the combined edit bound exceeds $w^{1-\epsilon}$ eventually.

For assertion 2 discard sources with $p_s<\sqrt N$. In a dyadic band $P_0\le p_s<2P_0$, take $X=4P_0/5$ below $3P_0/2$ and $X=6P_0/5$ otherwise. On either side of $p_s$ consider the first $\lfloor w/(4H)\rfloor$ consecutive windows at the second scale, taking $p_s$ as the common boundary of the two sides. Since $H=o(w)$ and $w=o(P_0)$, all starts are in $[X,2X]$. For each fixed window offset the physical start is an injective translate of $p_s$ within its subband. Averaging over offsets, at most twice the single-window exceptional bound of sources can have more than half their windows bad on a specified side. The counts for both sides sum over bands to the asserted order after shrinking $c_\epsilon$. In a block containing $s$, at least one side fits by the prime spacings. Its good windows give the edit bound as in assertion 1.

For sufficiently small $c_\epsilon$, $8(B+1)\le2^{r/2}$ at all the relevant scales. A gap-bit period $P$ forces a sign period $2P$ by multiplying the consecutive sign ratios $(-1)^{g_i}$. A constant row-$d$ parity forces $\Delta^{d+1}g=0\bmod2$, where $\Delta=1+S$ and $S$ is the one-step shift. Raising the order to the next power of two gives a gap period less than $2(d+1)$, or equal to one when $d=0$. This proves both claims on the cuts. Partition a linear block into consecutive subblocks of the second width. The ones containing no good source cover $o(N)$ sites, which proves the packing.

Finally take the packing with $\epsilon/2$. For each fixed $d$, an odd cell in each subblock is at least the cut gcd $m$ of the full block. Its support must contain a top half-gap at least $m$, since the maximum never increases. These witnesses have disjoint supports and their top entries sum to at most $O(N\log N)$ by prime counting. Thus $m\ll N^{2/15+\epsilon/2}\log N\le N^{2/15+\epsilon}$. An odd reading excludes any even gcd. The [route identity (2)](GILBREATH-ROUTE-GCD.md) identifies the gcd on a zero-payment plateau with the retained height, giving assertion 3.

## Finite check with no distribution hypothesis

**FINITE-EXACT.** On a block of $n$ odd primes put $S=\sum\chi_4(p)$, $C=\sum\chi_4(p) h_M(p)$, $J=\sum h_M(p)$ and let $k$ count the nonempty quarter pieces. For a period-$P$ sign template with fraction $u$ of plus signs, the absolute centered sum on a contiguous segment is at most the total positive centered mass in one period, $2Pu(1-u)\le P/2$. Therefore $E$ sign edits and period mean $a$ satisfy
$$
 |C|\le kP/2+2E+|J|\,|a|,\qquad n|a|\le |S|+P/2+2E.
$$
Eliminating $a$ gives an integer lower bound for $E$ valid simultaneously at all shorter periods as well.

Run `python3 -B gilbreath_deep_markers.py` here. The [checker](gilbreath_deep_markers.py) tests (1) and the edit inequality using all 131 nonempty squarefree products at most 100,000 from $3,7,11,19,23,31,43,47$. The blocks each have 16,384 consecutive odd primes. The middle column is the best quarter bound across this set at $P=32$. The last column minimizes the actual edit count at every period from 1 through 32 by majority on each residue class.

| First odd-prime index | Certified edits | Exact minimum |
|---:|---:|---:|
|65,536|24|7,872|
|81,920|20|7,841|
|98,304|1|7,880|
|114,688|11|7,858|
|131,072|3|7,900|
|147,456|16|7,886|
|163,840|14|7,882|
|180,224|38|7,884|

Even one certified edit excludes constant parity through row 15. The finite discrepancy bounds are much smaller than the true counts. These examples do not estimate the onset of the asymptotic theorem.

**OPEN.** Odd heights such as three can carry both parities on their multiples. These tests do not show deep gcd one. A sign edit can affect two gap bits, but a gap edit can flip an entire suffix of signs. The large sign-edit lower bound therefore has no automatic converse for gap edits. Neither the moving staircase nor Gilbreath follows from the estimates above.
