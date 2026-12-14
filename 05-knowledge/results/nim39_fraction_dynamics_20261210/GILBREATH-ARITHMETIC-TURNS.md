# Prime intervals that force a winner to pay, with arbitrary turns

Write $p_0=3,p_1=5,\ldots$, $g_i=(p_{i+1}-p_i)/2$, and $A(d,i)=(D^dg)_i$ for $Du_i=|u_{i+1}-u_i|$. A block of $w$ gaps supports the $w-d$ row-$d$ readings whose entire bases it contains. Call a cut *primitive* when those readings have gcd one, with the all-zero gcd taken as zero. A path grows a support one gap to the left or right at each step $j$. Its payment $m_j$ is the other parent's height. On a positive winning path the retained parent is the larger one and the height falls by $m_j$.

## Two scales for all moduli at once

**PROVED using the cited prime-distribution results, including a preprint.** For each fixed sufficiently small $\epsilon>0$ there is $c_\epsilon>0$ such that, for all large $N$, the following assertions hold through **every** row $0\le d\le c_\epsilon\log\log N$ of the first $N$ gaps.

* Every block of at least $N^{17/30+\epsilon}$ gaps has primitive cuts.
* Except for $O_\epsilon(N\exp(-c_\epsilon(\log N)^{1/4}))$ source indices $s$, **every** block containing $s$ with at least $N^{2/15+\epsilon}$ gaps has primitive cuts.
* In every block of at least $\delta N$ gaps, for fixed $\delta>0$, there are $\gg_{\epsilon,\delta}N^{13/15-\epsilon}$ disjoint subblocks with primitive cuts simultaneously at all those depths. Even changing fewer top entries than the number of these subblocks leaves the whole block primitive on all those rows.

These improve the $7/12$ exponent of [uniform route gcd](GILBREATH-ROUTE-GCD.md) and the [fixed-modulus disjoint marker count](../../../research/gilbreath_marker_count_exceptional_intervals_and_suffix_gcd_20261214.md). We combine the growing consecutive-cluster argument with a zero-density estimate in **two** ranges of the real part. The second assertion uses mean square in the physical start. There is no hypothesis on the location of the rightmost zeros.

**Consequence for unpaid turns.** Let $r$ be one less than the ceiling of the appropriate width in the first two assertions. If a winner survives to row $r$ at height $h\ge2$, then for **every** indicated $d$
$$
 \gcd(h,m_{d+1},\ldots,m_r)=1.
$$
Indeed the [route identity (2)](GILBREATH-ROUTE-GCD.md) on the row-$d$ cut of that support gives exactly this list. For each prime factor of $h$ some payment in this segment avoids that prime. In particular a run of zero payments at an odd height at least three, however often the path turns, cannot start by the indicated $d$ and continue through $r$. If the path stays odd throughout the segment, its total payment there is at least two. A run at height **one** has no such restriction. The intervals for different $d$ are nested and may charge the same step. The disjoint subblocks are witnesses on a cut, with no assertion that a single path pays independently for each one.

## Progressions in the two physical windows

Put $L=\log X$, $\ell=\log L$. For $v=1,2$ take
$$
 H=\lfloor X^{1-13v/30+\eta}\rfloor,\qquad
 \theta=\eta/100,\qquad Q=X^\theta,\qquad T=X^{1+3\theta}/H
$$
for fixed $0<\eta<1/100$. For integers $X\le y\le 2X$, put $I_y=(y,y+H]$. There is $B$, equal to $1$ or a prime $\le\exp(L^{1/3})$, independent of $y$, for which
$$
 \sum_{\substack{q\le Q\\(q,B)=1\ \text{or}\ q\le 2\sqrt L}}
 \max_{(a,q)=1}
 \left|\#\{p\in I_y:p\equiv a\bmod q\}
             -\frac H{\varphi(q)\log y}\right|
 \ll_\eta H\exp(-c L^{1/4}). \tag{1}
$$
This holds for every $y$ for $v=1$ and outside $O_\eta(X\exp(-cL^{1/4}))$ starts for $v=2$. Constants $c>0$ may decrease. The scope includes $q=1$. The small moduli are retained even if they share a factor with $B$.

### A joint density bound with slack

Write $N^*(\sigma,Q,T)$ for the total count with multiplicities of nontrivial zeros $\rho=\beta+i\gamma$ of primitive characters of conductor $\le Q$, with $\beta\ge\sigma$ and $|\gamma|\le T$. Include $\zeta$. For some $\kappa=\kappa(\eta)>0$,
$$
 N^*(\sigma,Q,T)\ll_\eta X^{(v-\kappa)(1-\sigma)}
 \qquad(0.55\le\sigma\le1). \tag{2}
$$

* For $0.55\le\sigma\le4/5$, use [Chen, Gupta and Li, Theorem 1.2, **v2**, p. 3](https://arxiv.org/pdf/2507.08296v2#page=3) (CITED preprint). Its $T$-smooth case applies because $q\le Q<T$. Its bound **per modulus** is $(qT)^{30(1-\sigma)/13+o(1)}$. Sum over at most $Q$ moduli. We have $QT\le X^{13v/30-0.95\eta}$ eventually, and $1-\sigma\ge1/5$, so both the $X^\theta$ loss and the $o(1)$ in the exponent fit inside the slack. Equivalently take a sufficiently fine fixed mesh in $\sigma$ and use monotonicity. The principal factor for modulus two also bounds the zeta term.
* For $4/5\le\sigma\le1$, use [Jutila, *On Linnik's constant*, Theorem 1, (1.8)](https://journals.msp.org/mscand/article/download/1943/1942/1974#page=2). The bound **summed over primitive characters** is $\ll_\nu (Q^2T)^{(2+\nu)(1-\sigma)}$. Here $Q^2T\le X^{13v/30-0.94\eta}$ eventually. Taking $\nu=1/10$ suffices. This avoids using an additive $o(1)$ in the exponent arbitrarily near one.

### The short interval and the conductor weight

Take $F=\exp(L^{1/3})$. From the possible exceptional conductor up to $F$ in Page's theorem remove one prime factor $B$, taking $B=1$ if there is none. For primitive conductors $f\le F$ occurring in (1), all nontrivial zeros up to $T$ satisfy
$$
 (1-\beta)L\gg L^{1/3}/\ell^{1/3}. \tag{3}
$$
Use Page for real zeros and the Vinogradov–Korobov region otherwise, including zeta. For $f\le 2\sqrt L$ use Siegel's bound $1-\beta\gg f^{-1/4}$ for a real zero as well. See [Harper, Zeros Result 1(ii)–(iii)](https://arxiv.org/pdf/1208.5992#page=8) and [Thorner and Zaman, (2.4)](https://arxiv.org/pdf/2108.10878#page=5). This choice permits ineffective constants.

First count with von Mangoldt weights. Subtract the [explicit formula immediately before Thorner and Zaman (4.2)](https://arxiv.org/pdf/2108.10878#page=9) at the endpoints with the same $T$, keeping the possible exceptional zero in the main list. Constant corrections cancel. The truncation costs $O(Q(X/T+1)L^2)$ across moduli, a power saving relative to $H$. Each character contributes a sum of
$$
 U_\rho(y)=\frac1H\int_y^{y+H} u^{\rho-1}\,du
$$
after division by $H$. In taking the maximum over classes we may sum absolute values of the **character sums over zeros** with coefficient $1/\varphi(q)$. A primitive character of conductor $f$ contributes with total coefficient
$$
 b_f\le\sum_{f\mid q,\ q\le Q}\frac1{\varphi(q)}
      \ll L^2/\varphi(f).
$$
This uses $\varphi(fm)\ge\varphi(f)\varphi(m)$ and the elementary bound $\sum_{m\le Q}1/\varphi(m)\ll L^2$. The induced Euler factors have no zeros in the open strip.

Drop for the moment zeros with $(1-\beta)L\le L^{3/10}$. By (3) they have $f>F$. Their total normalized contribution is
$$
 \ll L^2 F^{-1/2}\exp(v L^{3/10})
$$
by $\varphi(f)\gg\sqrt f$, (2), and $|U_\rho|\le X^{\beta-1}$. This step is needed before taking a mean square. On the remaining set $\mathcal R$ of zeros, counted with their primitive characters,
$$
 \sum_{\mathcal R} X^{v(\beta-1)}\ll_\eta \exp(-c L^{3/10}). \tag{4}
$$
Indeed group $j\le (1-\beta)L<j+1$ and apply (2) to each full strip above $0.55$, getting $O_\eta(e^{-\kappa j})$. For $\beta\le0.55+1/L$ the trivial bound $O(Q^2TL)$ on the zero count suffices since $13/30<0.45$. Here and below use the [unit-height zero count](https://arxiv.org/pdf/2108.10878#page=10).

For $v=1$, (4) and $b_f\ll L^2$ conclude the estimate. For $v=2$, for any one primitive character $\chi$ of conductor $f$ and its remaining zeros $\mathcal R_\chi$,
$$
 \frac1X\sum_{X\le y\le2X}
 \left|\sum_{\rho\in\mathcal R_\chi} U_\rho(y)\right|^2
 \ll L^2\sum_{\rho\in\mathcal R_\chi} X^{2(\beta-1)}.
$$
Jensen bounds the left side by $O(1/X)$ times the integral of $|\sum u^{\rho-1}|^2$ over $[X,3X]$, since each point occurs in at most $H+1$ windows. The normalized integral kernel for a pair of zeros is $O(X^{\beta+\beta'-2}/(1+|\gamma-\gamma'|))$ by integration. The row sums of the reciprocal factor are $O(L^2)$ by the unit-height count and the harmonic series. Use $2ab\le a^2+b^2$. Finally $\sum_{f\le Q}\sum_{\chi\bmod f}^{*} b_f^2\ll L^6$. Cauchy–Schwarz over primitive characters and (4) bound the mean squared normalized error by $O(\exp(-cL^{3/10}))$. Markov gives the stated exceptional set.

Prime powers cost $O(Q\sqrt X L^2)$ uniformly for $v=1$, and $O(QH X^{-1/2}L^2)$ in mean over $y$ for $v=2$ by counting each in at most $H+1$ intervals. Use Markov again. Replacing $\log p$ by $\log y$ costs $O(QH^2/X)$ since $\log p-\log y=O(H/X)$ and there are at most $H$ candidates. All these errors have power savings on their respective scales. This proves (1).

## From prime intervals to primitive cuts

For each good interval use the [consecutive-cluster construction and large-divisor count](GILBREATH-ROUTE-GCD.md). Here are the parameter checks for the shorter lengths.

For each prime $p\le\sqrt L$ use $k=\lfloor L^{1/20}\rfloor$ shifts $b_i=2p r_i$ with $r_i$ the first $k$ primes greater than $k$. These form an admissible tuple and $b_i\ll L^{1/2}k\log k<(\log y)/k^2$. Take $n$ in the integers of $(y,y+H-\lceil L\rceil]$. The interval for each shifted prime differs from $I_y$ by $O(L)$ endpoints, hence the total progression cost increases by at most $O(QL)$. Centering at the actual prime count costs at most a further polynomial in $L$ times the error by the sum of $1/\varphi(q)$. Thus (1) gives [Maynard, Hypothesis 1 and Theorem 3.1](https://arxiv.org/pdf/1405.2593#page=2) with level exponent $\theta/2$ and parameter $x=y$. The required saving $L^{-100k^2}$ follows since $k^2\log L=o(L^{1/4})$, and the integer counts cost only $O(1)$ per progression. The prime density condition holds with $\delta=1/5$ since $\varphi(B)/B\ge1/2$. The consecutive clause produces $\gg_\eta\log k$ consecutive primes all equal modulo $2p$, since $k^5+k\log L=o(\log H)$. Equation (1) for $q=2p$ supplies both reduced classes $1,-1$ in the interval.

For $d\le c_\eta\ell$ this yields $d$ consecutive half-gaps divisible by $p$, and at least one half-gap not divisible by $p$. Were every row-$d$ reading divisible by $p$, the previous row would be constant modulo $p$, with a zero from the run, and descending would give the contradiction that every gap is divisible. At $d=0$ use the nonmultiple directly.

For $p>\sqrt L$, take $m=\lfloor\ell\rfloor$ and shorten $c_\eta$ so $d\log2\le\ell/8$. The consecutive gaps in $I_y$ contain $\gg H/L$ sliding packets of $d+m$ gaps with total prime span $\le S=\lceil L\ell^2\rceil$ by summing spans and (1). The count of possible words on which all $m$ readings have some common prime divisor $>\sqrt L$, allowing the all-zero case, is at most
$$
 (S+1)S^d\bigl(2^d(1+S/\sqrt L)\bigr)^m.
$$
Indeed choose a divisor up to $S$ or the all-zero case, specify $d$ gaps and then invert $d$ endpoint folds per new reading. By [the tuple bound (3)](GILBREATH-RARE-CUTS.md), each fixed word with $u=d+m+1$ prime sites has $\ll_\eta H(C_\eta u\log\ell/L)^u$ translates in $I_y$. Use sieve primes from $\ell^4$ to $H^{1/(32u)}$ as $\log H\asymp L$. The logarithm of the product of the bounds divided by $H/L$ is at most $-m(\ell/2-d\log2)+O_\eta(\ell\log\ell)$, which tends to minus infinity. Thus the cut gcd is one for all indicated $d$.

Now take $\eta<\epsilon/2$. For the uniform rank result write $P$ for the last prime of a proposed block. Use $X=P/2$ and the interval ending at $P$ of length $\lfloor X^{17/30+\eta}\rfloor$. It fits because $P\ll N\log N$, while $P\ge2N^{17/30+\epsilon}$ ensures $\log\log X\sim\log\log N$. A cut containing a primitive subcut is primitive.

For the exceptional-source result discard $p_s<\sqrt N$. In each dyadic band $P\le p_s<2P$, put $X=P$ for a right window $(p_s,p_s+H]$ at the second scale. For a left window ending at $p_s$ split the band to keep its start in $[X,2X]$. On $[P,3P/2)$ take $X=4P/5$, and on $[3P/2,2P)$ take $X=P$, each with its own $H=\lfloor X^{2/15+\eta}\rfloor$. For each choice the physical start is an injective translate of $p_s$. Summing the exceptional bounds over bands gives the stated estimate after absorbing powers of $\log N$. A block containing $s$ extends at least half its width in one direction from $p_s$ in prime spacings, so the corresponding window fits. The disjoint assertion follows by partitioning any long block into successive blocks of the smaller rank width. Those lacking a good source cover $o(N)$ indices. An edit can affect at most one member of this disjoint family.

## The actual number of early free turns

A primitive cut gives one forced payment. Here is a different bound on **which steps** can be cheap. It lets the exceptional depths depend on the entire path. This uses the [inverse count for a whole sibling bill](../../../research/gilbreath_total_toll_route_count_superpolylog_exception_sieve_20261214.md), replacing the single total budget by an individual scale for each step.

**PROVED.** Now let $L=\log N,\ \ell=\log L,\ D_0=\lfloor\log_2 L\rfloor$, and fix $A>0$. In **each** block of $w\ge N^{17/30+\epsilon}$ of the first $N$ gaps, all but $O_{\epsilon,A}(w/\ell^A)$ starting gaps have the following property simultaneously for every path and every prefix length $1\le k\le D_0$ available on that path. Paths may leave the block.
$$
 \sum_{j=1}^k\left[\log \frac{L}{2^{j-1}(m_j+1)}\right]_+
 \ll_{\epsilon,A} k\log\ell. \tag{5}
$$
This does not require a winning path. In particular set $d_\beta=\lfloor(1-\beta)\log_2 L\rfloor$, $0\le\beta<1$. Among the first $k\le d_\beta$ steps the number $z$ with $m_j+1\le L^\beta$ satisfies
$$
 z(d_\beta-k+1)+\binom z2\ll_{\epsilon,A} k\log\ell. \tag{6}
$$
Each such step contributes at least $(d_\beta-j+1)\log 2$, and the last $z$ positions minimize their sum.

Taking $\beta=0$ counts **all** zero siblings. None can occur before $c_{\epsilon,A}\ell/\log\ell$. Through any fixed fraction below one of $D_0$ there are at most $O(\log\ell)$, and through $D_0$ at most $O(\sqrt{\ell\log\ell})$. Thus the unpaid turns of [Nim-weighted interpolation](NIM-TURN-MISMATCH.md) in the first $D_0$ steps contribute at most $O(\sqrt{\ell}(\log\ell)^{3/2})=o(\ell)$ in total weight since $w(j)\le 1+\log_2 j$ there. In particular the unconditional super-$\log\log n$ weight for $n$ comparable with $N$ cannot be supplied by these **early** unpaid turns at any such good origin. The step $j$ growing from depth $j-1$ to $j$ is the reverse of deletion $j$ in that interpolation. The direction comparison at the last step of a prefix may depend on an additional step, which is harmless because we counted all zeros.

### Count the bad profiles

First take a prime-value interval of length $Y$ in $[P,2P]$ with $\sqrt N\le P\ll N\log N$ and $Y\ge P^{17/30+\eta}$ for fixed $0<\eta<\epsilon/2$. Trim $O(D_0)$ sources at the ends, so every path considered remains inside. Here $\log Y\asymp L$. Put $M=\lceil L\ell^{A+3}\rceil$. A gap greater than $M$ in half-gap units can spoil at most $2D_0+1$ sources. Their total is $O_A(D_0 Y/M)$ by the physical span. For the rest each gap is at most $M$.

Fix $k$ directions and let $a_j$ be the integer part of the $j$th summand of (5). At each step with $a_j>0$, given the already exposed top interval, the sibling is a function of the new extreme gap through $j-1$ absolute-value folds. Therefore the number of possible new gaps is bounded by
$$
 2^{j-1}\left\lfloor\frac{L e^{-a_j}}{2^{j-1}}\right\rfloor\le L e^{-a_j}.
$$
If $a_j=0$ allow all $M$ choices. Including the seed, the number of words per profile is at most $M^{k+1}\exp(-\sum a_j)$. Each word gives $k+2$ distinct offsets of diameter at most $2(k+1)M$. As above, the [tuple estimate (3)](GILBREATH-RARE-CUTS.md) gives $\ll_\epsilon Y(C_\epsilon(k+2)\log\ell/L)^{k+2}$ translates. The $(2(\ell+1))^k$ bound on the number of direction and profile pairs allows arbitrary path choices. Hence the number of sources admitting a path with left side of (5) exceeding $C k\log\ell$ is at most
$$
 \frac YL \exp\bigl(-C k\log\ell+O_{\epsilon,A}(k\log\ell)\bigr)
$$
on the capped part. The $k$ lost in rounding fits the error. Take $C$ large depending on $\epsilon,A$ and sum over $k$. Including the trimmed and overlarge-gap cases gives $O_{\epsilon,A}(Y/(L\ell^A))$ exceptional sources. By (1) the interval contains $\gg_\epsilon Y/L$ primes, using disjoint windows of length $\lfloor P^{17/30+\eta}\rfloor$.

Finally split the rank block by the dyadic bands for $P$, discarding prime values below $2\sqrt N$ and pieces shorter than $P^{17/30+\eta}$ in physical length. These discarded pieces have $O(\sqrt N+(N\log N)^{17/30+\eta}\log N)=o(w/\ell^A)$ sites even by counting integers. Sum the relative estimate on the remaining pieces to prove (5).

**FINITE-EXACT failure of a stronger local claim.** The 16 consecutive half-gaps between 5483 and 5641 are
$$
 (9,1,2,6,1,3,2,13,3,3,2,4,5,16,8,1).
$$
The winner starts at $5531\to5557$ and ends at height three. The only positive payments are $m_1=3$, $m_3=1$, and $m_{10}=m_{12}=m_{13}=2$. Every cut through row 12 is primitive. Yet steps $4,6,8,14$ are all unpaid odd turns and carry four of the seven units of Nim weight. The first three occur on the height-nine plateau, even while the full-width cuts are primitive. The moving subcone and the full cut are different supports.

Run `python3 -B gilbreath_arithmetic_turns.py` in this directory. The [checker](gilbreath_arithmetic_turns.py) reconstructs this prime winner and tests the counting bound for the base-two versions of the integer profiles with $L=M=8$, all 559,232 positive word and direction pairs of lengths one to four steps. The asymptotic statements rely on the proofs above.

**OPEN.** The uniform theorem forces a payment before the indicated width from a shallow cut. The profile estimate controls many individual payments through the much smaller depth $D_0$ with exceptional origins. Neither controls the sum of late uncovered Nim weights on the moving winner of an arbitrary orange cell. The staircase $x\ge3t$ remains open.
