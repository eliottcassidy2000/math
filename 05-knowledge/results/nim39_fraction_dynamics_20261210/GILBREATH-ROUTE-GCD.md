# Every long prime route has relatively prime terminal height and payments

**PROVED using the cited sieve and zero estimates.** Let $q_0=3,q_1=5,\ldots$ be the consecutive odd primes. Put $g_i=(q_{i+1}-q_i)/2$, $D v_i=|v_{i+1}-v_i|$, $A(d,i)=(D^d g)_i$. Fix $0<\epsilon<5/12$. There exists $c_\epsilon>0$ such that, for all large $N$, in **every** block of $W\ge N^{7/12+\epsilon}$ of the first $N$ gaps and for **every** $0\le d\le c_\epsilon\log\log N$,
$$
 \gcd\bigl(A(d,i):\ [i,i+d+1)\subseteq\text{block}\bigr)=1. \tag{1}
$$
This uses the ordinary gcd, taking $\gcd(0,\ldots,0)=0$. In particular even the gcd of *all adjacent differences* of these readings is one when the next depth is in range. A residue common to the entire cut modulo any integer greater than one is impossible there.

On a [winner path](GILBREATH-SIX-LOSS.md), each step subtracts the smaller parent, called the payment, from the winning parent. Follow any such path from this depth $d$ to the apex of the block, and let $h$ be the terminal height in half-gap units. Then

* For **each** prime divisor of $h>1$, some payment after the cut is nonzero modulo that prime. Different divisors may use the same payment.
* In particular a raw six ($h=3$) at the apex comes from **at least raw eight on its own ancestry** at every such cut. Neither a ceiling hypothesis on neighboring values nor a marked endpoint is needed.
* Every orange apex forces at least one positive payment after each such cut. This is one payment in each nested list, potentially the same one. The theorem gives no cumulative bound of the size $g_s-1$ required to exclude an orange descendant of $s$.

The [prime-race parity argument](GILBREATH-STAIRCASE-COLLATZ.md) reaches much deeper for the divisor 2. The advance here concerns odd factors, especially the sixes, and simultaneous control of **all** moduli. The separate [typical-source theorem](GILBREATH-SIX-LOSS.md) gives numerous early losses with an exceptional set. Equation (1) has no exceptional blocks of the stated size.

## Exact invariant for arbitrary routes

Take any row of nonnegative integers. Start from one entry $u$ and enlarge its interval by adding one neighbor at a time on either side. At step $j$ let $b_j$ be the other parent's height. No winner condition is needed for
$$
 \gcd(\text{entries spanned})=\gcd(u,b_1,\dots,b_j)
 =\gcd(\text{current apex}, b_1,\dots,b_j). \tag{2}
$$
For the first equality the new outside entry $v$ passes through $j-1$ folds $z\mapsto|z-a|$ to give $b_j$. Each $a$ depends only on old entries, so is divisible by every common divisor of the old segment. Hence $b_j\equiv\pm v$ modulo every such divisor. If all old entries vanish then $b_j=v$. Induct. The second equality follows by successive replacements of the running height $y$ by $|y-b_j|$ with $b_j$ retained. For a winner the payments also add to $u-h$.

**Descent.** If a whole row $D^dv$ is zero modulo $p$ and $v$ has a run of $d$ entries divisible by $p$, the entire $v$ is zero modulo $p$. Indeed $D^{d-1}v$ is constant modulo $p$ and the run gives a zero there. Repeat on the shorter depths. For $d=0$ nothing is required. This works for composite moduli too. With no seed of divisibility, $(1,4)$ already gives a difference divisible by three. The signs in the folds are why Pascal arithmetic alone works automatically only modulo two.

## Prime-value form of the theorem

Write $L=\log X$, $\ell=\log L$. We prove (1) for all the gaps between primes inside each $I\subseteq [X,2X]$ of length $Y\ge X^{7/12+\epsilon}$, and $d\le c_\epsilon\ell$. All endpoints can be rounded at a cost of $O(1)$. We use slack in $\epsilon$ throughout. Two complementary arguments handle small and large prime divisors of a putative gcd.

### Small divisors by a consecutive cluster

We first give the analytic detail needed to let the number of consecutive primes grow **in each short interval**. The fixed-size conclusion in Maynard's Theorem 3.4 by itself does not give this uniformity.

**Distribution estimate.** For some $\theta>0$ depending on $\epsilon$, put $Q=X^\theta$. There is a $B$, either 1 or a single prime at most $\exp(L^{1/3})$, such that for any $J\subseteq[X,3X]$ of length $\le Y$,
$$
 \sum_{\substack{2\le q\le Q\\(q,B)=1}}
 \max_{(a,q)=1}
 \left|\sum_{p\in J,\ p\equiv a\bmod q}\log p-\frac{|J|}{\varphi(q)}\right|
 \ll_\epsilon Y\exp(-L^{1/4}). \tag{3}
$$
Here and below $p$ in a prime sum denotes a rational prime. To see (3) take $T=X^{1+2\theta}/Y$, with $\theta$ so small that
$(Q^2T)^{12/5+\nu}\le X^{1-\kappa}$ for fixed $\nu,\kappa>0$. We can also take $\theta<1/30$ and $Q^2T\le X^{5/12}$. On primitive conductors $f\le F=\exp(L^{1/3})$ remove a prime factor $B$ of the at most one exceptional conductor in Page's region for $F$, taking $B=1$ if none exists. For remaining $f\le F$, every nontrivial zero $\rho=\beta+i\gamma$, $|\gamma|\le T$, satisfies
$$
 (1-\beta)L\gg L^{1/3}/\ell^{1/3}.
$$
For the possible real zero at each modulus use Page's bound after removal. For other zeros use the Vinogradov–Korobov region. The zeta factor is included. [Harper, Zeros Result 1(ii),(iv)](https://arxiv.org/pdf/1208.5992#page=8) and [Thorner–Zaman, (2.4)](https://arxiv.org/pdf/2108.10878#page=5).

Subtract the [explicit formula before Thorner–Zaman (4.2)](https://arxiv.org/pdf/2108.10878#page=9) at the two endpoints, including any exceptional zero in the sum. Constant corrections cancel. The truncation and prime-power errors summed over moduli cost $O(Q(X/T+\sqrt X+1)L^2)$, a power saving against $Y$. Each zero contributes at most $O(Y X^{\beta-1}/\varphi(q))$ by integrating $u^{\rho-1}$ over $J$. For a primitive character of conductor $f$ its induced characters over multiples of $f$ give total coefficient
$$
 \sum_{f\mid q,\ q\le Q}1/\varphi(q)\ll L^2/\varphi(f),
$$
by $\varphi(fm)\ge\varphi(f)\varphi(m)$ and the Mertens product bound. The induced Euler factors have no zeros in the open strip. For $f>F$ the coefficient saves $\exp(-L^{1/3}/2)$ up to polynomial log factors by $\varphi(f)\gg\sqrt f$.

For clarity, the density bound used here counts **all primitive characters up to $Q$ together**, not separately at each modulus. By [Harper, Zeros Result 1(iv), product $G_Q$](https://arxiv.org/pdf/1208.5992#page=8) their total number of zeros with $\beta\ge\sigma\ge1/2$, $|\gamma|\le T$, is
$$
 \ll_\nu (Q^2 T)^{(12/5+\nu)(1-\sigma)}.
$$
The portion $j\le(1-\beta)L<j+1$ with $\beta\ge1/2$ therefore contributes $O_\epsilon(e^{-\kappa j})$ to the **unweighted** sum of $X^{\beta-1}$. For $f\le F$ start this sum at $j\gg L^{1/3}/\ell^{1/3}$. For larger conductors use their coefficient saving. Zeros below $1/2$ cost $O(Q^2 T L X^{-1/2})$ before coefficient logs by the [unit-height zero count](https://arxiv.org/pdf/2108.10878#page=10). This proves (3), with room to absorb powers of $L$. Partial summation using all subintervals gives the analogous prime counts with main term $\int_J du/\log u$ divided by $\varphi(q)$. For total prime counts use the short-interval prime number theorem, for example [Thorner–Zaman, Theorem 1.1 with modulus 2](https://arxiv.org/pdf/2108.10878#page=1).

**Application of the consecutive clause.** For every prime $p\le L^{1/2}$ take $k=\lfloor L^{1/20}\rfloor$ and the $k$ shifts $b_i=2p r_i$, where $r_i$ are the first $k$ primes larger than $k$. This set is admissible. Every prime $\le k$ dividing $2p$ sees only zero, every other such prime misses zero, and a larger prime cannot be covered by $k$ shifts. We have $b_i\ll L^{1/2}k\log k < L/k^2$ for large $X$. Apply [Maynard, *Dense clusters of primes in subsets*, Hypothesis 1 and Theorem 3.1](https://arxiv.org/pdf/1405.2593#page=2) to the integers of the middle half of $I$, the full set of primes, and $n+b_i$, with $x$ the integer part of $X$, decreasing $\theta$ slightly for rounding. These integers lie in $[x,2x)$ after harmless endpoint trims.

The two integer distribution hypotheses follow from an $O(1)$ counting error per progression and $Q\ll Y^{1/2}$. For each shift, (3) and partial summation give the prime distribution hypothesis with error much smaller than the required $Y/L^{100k^2}$, since $k^2\log L=o(L^{1/4})$. To center on the actual total prime count, the same saving for that count follows either from the modulus 2 estimate of Thorner–Zaman or the proof of (3) for the zeta factor. The average prime density condition holds with a fixed $\delta=1/4$ since $\varphi(B)/B\ge1/2$. All slopes are 1 and $k<L^{1/5}$. By the [consecutive-primes clause and its proof (6.13)–(6.14)](https://arxiv.org/pdf/1405.2593#page=9) there is a cluster of $\gg_\epsilon\log k$ **consecutive** primes among these translates. The lower bound on the count of successful $n$ is positive, since $k^5+k\log L=o(L)$. The cluster lies in $I$ and is constant modulo $2p$.

Thus there is a run of at least $d$ consecutive half-gaps divisible by $p$ for all $d\le c_\epsilon\ell$ with $c_\epsilon$ small enough. If all the $d$th readings were multiples of $p$, descent would force all the primes of $I$ into a single residue modulo $2p$. This contradicts [Thorner–Zaman, Theorem 1.1, Remark 1.3 and (1.6)](https://arxiv.org/pdf/2108.10878#page=2) for $2p\le2\sqrt L$, which supplies primes in both $1$ and $-1$ modulo $2p$. In this range a possible exceptional real zero contributes a negligible relative error.

### Large divisors by counting endpoint choices

Let $m=\lfloor\ell\rfloor$ and take $d\le c_\epsilon\ell$ with $c_\epsilon\log2<1/8$. In $I$ consider all sliding words of $d+m$ consecutive gaps. Their number is $\gg Y/L$ and their total prime span is $\le(d+m)Y$. Hence $\gg Y/L$ of them have prime span at most $H=\lceil L\ell^2\rceil$.

If the whole row had common prime divisor $p>\sqrt L$, every one of these short words would have all $m$ depth-$d$ readings divisible by $p$. For each word it suffices to consider primes $\sqrt L<p\le H$ and one extra case of all readings zero, since no reading exceeds $H$. This costs at most $H+1$ choices, even allowing the divisor to vary by word.

Choose the first $d$ positive half-gaps in at most $H^d$ ways. For each new endpoint its depth-$d$ reading has at most $1+H/\sqrt L$ possible values, each with at most $2^d$ preimages by the fold argument. With $K=d+m+1$ distinct prime offsets, the number of possible words is at most
$$
 (H+1)H^d\big(2^d(1+H/\sqrt L)\big)^m.
$$
This includes $d=0$. Each word has $\ll_\epsilon Y(C K\log\ell/L)^K$ translates by the [uniform tuple sieve (3)](GILBREATH-RARE-CUTS.md). Use that proof with interval length $Y$, primes up to $Y^{1/(32K)}$, lower cutoff $\ell^4$ and $\log Y\asymp L$. Here all primes already exceed the upper sieve cutoff. Multiply these estimates and divide by $Y/L$. The logarithm of the result is at most
$$
 -m(\ell/2-d\log2)+O_\epsilon(\ell\log\ell)\longrightarrow-\infty.
$$
This contradicts the number of short words. In particular the zero row is excluded. Together the two divisor ranges prove the prime-value assertion.

### Passage to indices and scope

For a block of $W$ gaps ending at prime $x=q_b$, take the last interval of prime values $(x-W/2,x]$. It lies inside the block since every gap has length at least two. Use $X=x/2$, so $W\le X\ll N\log N$, and the interval length is at least $X^{7/12+\epsilon/2}$ eventually. Apply the result with smaller slack and adjust $c_\epsilon$. The gcd of an entire row divides the gcd on this subblock. This proves (1). Partitioning a much longer row into disjoint windows also gives many separate nonmultiples for each prime divisor. A winner path need not pay independently for different subwindows.

**FINITE-EXACT checks.** Run `python3 -B gilbreath_route_gcd.py`. It checks every prefix on 500,000 routes on length-six tapes over $0,\ldots,4$, and 374,625 descent instances on the alphabet $0,\ldots,5$. Through prime 100,000, among depths 0 to 12, the longest contiguous row segment with gcd different from one has length 17, on row 11 over primes 85837 to 86197. On row 6 there is a length-14 segment of gcd 8. A bound inferred by forcing every very short patch to be primitive would fail.
