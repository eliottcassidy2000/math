# One winner per height band and a test on positive intervals

**PROVED reduction.** To force eventual Gilbreath it suffices to test **strictly positive, nonconstant intervals** in the shrinking rows. For one kind of interval the test uses just two values $m,m+q$ and charges its length against the smaller value $m$. The second kind costs at most one interval per dyadic height band. Both tests can discard every interval with an even Pascal read specified below. No run estimate on intervals containing a zero is required.

**PROVED obstruction.** The logarithmic number of bands really can cost a logarithmic factor, even with maximum gap $O(\log N)$, a growing wheel, and a positive density of mismatches for all shifts $P\le N^{1-\delta}$ on every interval of at least $128P$ tested sites. A deterministic model has gcd one on all sufficiently wide cuts through depth $N^{1-\delta}$, for every fixed $\delta>0$. Its last cell is still a raw six. The restriction to positive intervals and the payment weight matter at the same time.

**OPEN on consecutive primes.** The growth estimates needed on positive intervals have not been proved for primes. The model supplies no prime realization. Its ordinary gaps stay within a bounded distance of their mean, which is a strong restriction absent from the prime problem.

## The finite test

Take a **positive** integer word of length $N$, with $Dv_i=|v_{i+1}-v_i|$. Fix $b\ge2$, a row budget $1\le R\le N$, and $G$ the initial maximum. Write $T_{b-1}$ for the first row with maximum below $b$, or $N$ if there is none. Use only rows $r<R$.

On a strictly positive nonconstant consecutive interval $v_0,\ldots,v_d$ of one such row, put
$$
 q=\gcd_{1\le i\le d}|v_i-v_0|,\qquad
 \omega=\bigoplus_{i\subseteq d}\left(\frac{v_i-v_0}{q}\bmod2\right),
$$
where $\subseteq$ means binary submask. Keep only intervals with $q\ge b$ and $\omega=1$. The parity test is on the normalized entries, including when $q$ is even. Write $M_r$ for the maximum of the **entire** row.

* When $M_r<2q$, the values in a retained interval must be precisely $m,m+q$ with $0<m<q$. Let $A$ be the maximum score $d(m+q)/m$.
* When $M_r\ge2q$, let $B$ be the maximum $d$. These intervals may have more than two values. The whole-row maximum can also put a two-valued interval in this class.

Empty maxima are zero. Let $J$ count the bands $[H,2H)$, $H=b\,2^j$ with $j\ge0$, visited by the row maximum before $\min(R,T_{b-1})$.

**Theorem.** With natural logarithms,
$$
 \boxed{\quad \min(R,T_{b-1})\le
 J\big(\max(1,A/2,B)+(\log 2) A\big).\quad} \tag{1}
$$
In particular $J\le1+\lfloor\log_2(G/b)\rfloor$ when $G\ge b$. The factor $\log 2$ can be replaced on each band by the logarithm of the ratio between the starting and ending heights of its chosen winner.

The two ingredients are the [maximum-cut clock](GILBREATH-MAXIMUM-CUTS.md) and the [positive predecessor at a drop](GILBREATH-DYNAMIC-BREAKS.md). The [cap-twelve analysis](../../../research/gilbreath_gap_twelve_height_three_sharp_third_drop_20261213.md) used a first predecessor in $\{1,4\}$ to time one height-three plateau. Here a single trajectory joins many such drops without requiring each intermediate winner to have the global maximum.

### Proof

In each band the rows under consideration form one interval. Choose a cell attaining the global maximum on its last row and follow its larger parent backward to the first row of the band. Its height always lies in $[H,2H)$ since heights increase weakly backward and every row has maximum below $2H$. In forward time the chosen heights break into runs of equal values, say $k_0>k_1>\cdots>k_s$. Let their lengths in rows be $\tau_i$.

For any one run of height $k$ and length $\tau$, use the final cell of this run. Its width-$\tau$ supporting interval on the run's first row consists entirely of multiples of $k$. Indeed all $\tau-1$ intervening siblings are zero, so this is the [route gcd identity](GILBREATH-ROUTE-GCD.md#exact-invariant-for-arbitrary-routes). Since the cap is below $2H\le2k$, that interval uses only $0,k$.

For $i>0$ let $h=k_{i-1}$, $k=k_i$, $m=h-k$. The preceding width-$(\tau_i+1)$ interval has all entries congruent modulo $k$ and contains $h$. Under the cap it therefore uses just $m,h$, both present because the payment at the entrance is $m$. Its difference gcd is $k$. Its actual apex is $k$, so $\omega=1$ by dividing the first differences by $k$ and using XOR thereafter modulo two. Thus
$$
 \sum_{i>0}\tau_i
 \le A\sum_{i>0}\frac{k_{i-1}-k_i}{k_{i-1}}
 \le A\log(k_0/k_s)<A\log2
$$
when $A>0$. If $A=0$ there are no such runs. All these payments occur on the same path, which justifies the logarithm. Picking a different maximal cell at every drop would lose that justification.

For the first run only, if $\tau_0=1$ charge one row. Otherwise its supporting interval must contain a zero, since a constant interval of length greater than one dies immediately. In particular this cannot be the positive top row. Pull the interval back at least one step, always using the entire cone of the same terminal cell. While the current interval is divisible by $k_0$, the preceding one has a common residue modulo $k_0$. A nonzero residue makes it strictly positive, and one can stop. If every preceding residue vanishes, stop at the positive top row. In either case the resulting interval has width $d+1\ge\tau_0+1$ and all differences divisible by $k_0$. It is nonconstant since its apex is $k_0>0$ at depth $d\ge1$. Its difference gcd divides that apex, hence equals $k_0$. Again $\omega=1$. If its row has maximum at least $2k_0$, charge $d\le B$. Otherwise its smaller value $m$ satisfies $m<k_0$ and $d\le Am/(m+k_0)<A/2$. Thus $\tau_0\le d\le\max(A/2,B)$ when $\tau_0>1$. Summing the two costs over the bands proves (1).

**Local shape.** Applying the [two-mark turn bound](GILBREATH-DYNAMIC-BREAKS.md) across a pair of successive runs would require an additional hypothesis. Its proof needs the old marks on the predecessor interval to have survived from the earlier row, which is automatic for a global maximum. On this single path only the selected old mark is known to have that age. A different old mark on the same strip could have paid recently. Thus the two-mark conclusion is justified when all old marks on that interval have age at least $\tau_{i-1}$, because the band already supplies the row cap below $2k_{i-1}$. Inequality (1) requires none of those additional ages.

## Consequences for primes

Use the first $N$ half-gaps starting at 3. Fix $0<\sigma<1$ and set $R=\lfloor N^{1-\sigma}\rfloor$. For $b=3$, **a sufficient condition for eventual wall safety** is
$$
 A+B=o\left(\frac{R}{1+\log G}\right). \tag{2}
$$
Indeed (1) then gives $T_2<R$. A nonbinary apex on these $N$ gaps could only be two and would require the whole row-$T_2$ cut to be even. This contradicts the [unconditional gap mismatch argument](GILBREATH-MAXIMUM-CUTS.md#what-an-actual-prime-failure-would-force) at sufficiently large $N$. An effective cutoff and initial verification would still be needed for all depths. For $b=2$ the same condition gives $T_1<R$, excluding any sufficiently late staircase violation with $x<3t$ by applying the argument at $N=x+t+1$.

For example, at $R=\lfloor N^{99/100}\rfloor$, one may permit $N^{74/75+o(1)}$ as an upper bound for **each** of $A,B$. In the first class this allows widths of order $N^{74/75}m/(m+q)$, growing linearly in the payment fraction. In the second class there is no height penalty. One can also test only the specific initial cones in the proof for the second class. The [growing-depth estimates](GILBREATH-GROWING-CUTS.md) cover much shallower ranges and do not establish (2).

## Sharpness with a logarithmic peak

Here is a deterministic extension of the [growing-wheel example](GILBREATH-DYNAMIC-BREAKS.md#a-growing-wheel-with-dense-mismatches-and-a-large-final-apex). For a sequence of lengths $N\to\infty$ it satisfies
$$
 \begin{aligned}
 G&=\Theta(\log N),& \quad \sum_i g_i&\sim N\log N/2,\\
 T_2&=N,& A&=\Theta(N/\log G),\qquad B=0
 \end{aligned}
$$
with $b=3,R=N$. The rightmost site is the only nonbinary cell from row one onward. Thus each positive-depth left-wall reading except the last is binary. The apex is three. The top left entry is large. These are synthetic half-gaps and the wheel condition is only the existence of a translation avoiding any prime up to the stated growing bound.

Let $u$ be a large integer and put $T=2^u$, $D_0=16u$. Take $W\sim\log T$ odd and divisible by every odd prime through $\sqrt{\log\log T}$. Such a multiple exists because the product is $o(\log T)$. The right spike is $E=W\lceil3D_0/W\rceil$. Write the word backward, spike first, as $(E,v_0,\ldots,v_{N-2})$. The ordinary entries begin with $v_0=(W+1)/2$. The construction below uses the target height
$$
 h_* = E-v_0-(u-2),\qquad
 n_h=\lceil D_0/h\rceil,\qquad J_*=1+\sum_{h=3}^{h_*} n_h,\qquad
 N=J_*T+5 .
$$
Here $h_*=\Theta(D_0)$, $J_*\sim D_0\log D_0$ and $\log N\sim\log T$.

Set binary coefficients $v'_j$ to one just at
$$
 j=1+\sum_{a=h}^{h_*} n_a,\qquad h=h_*,h_*-1,\ldots,4,
$$
and to zero elsewhere. Put $C_i=\bigoplus_{j\subseteq i}v'_j$ and
$$
 c_i=C_{\lfloor i/T\rfloor}\oplus
 \left(\operatorname{popcount}(\lfloor i/8\rfloor\bmod(T/8))\bmod2\right).
$$
The second term is a repeated Thue–Morse word, each bit held for eight sites. Use the wheel rule from [the two time scales](GILBREATH-DYNAMIC-BREAKS.md#the-two-time-scales). In the signed coordinates $2v_i-W$ alternate $1,-1$ and at each phase change at $l$ replace the six sites starting at $l-2$ with $(-1)^{c_{l-1}}(1,3,3,5,3,1)$, resuming alternation with the opposite sign. This gives
$$
 v_i\bmod2=(v_0+i)\bmod2\ \oplus c_i,\qquad
 z_i=|v_{i+1}-v_i|=1\oplus c_i\oplus c_{i+1}.
$$
The cumulative offsets of twice the half-gaps in this order, reduced modulo $W$, stay in $\{0,1,4,7,9,12,15,16\}$. The set misses a class at every odd prime dividing $W$, and reversal preserves that property. All ordinary entries are $(W+O(1))/2$.

### Exact payment schedule

Row one in reverse is $(E-v_0,z)$. At step $t$ from row $t$ to $t+1$, the spike's sibling is $(\Delta^{t-1}z)_0$, where $\Delta=1+S$ on bits. At $t=1$ this pays one. For $t\ge2$ the reading is $(\Delta^t c)_0$. Each binary digit at place $2^j$ of $i$ is $\binom{i}{2^j}\bmod2$, and the submask test gives
$$
 C_{\lfloor i/T\rfloor}=\bigoplus_j v'_j\binom{i}{jT}\pmod2 .
$$
Thus the nonzero payments for $t\ge2$ occur **exactly** at $8,16,\ldots,T/2$ among powers of two, and at $jT$ for $v'_j=1$. This follows from the Newton coefficient identity $(\Delta^t\binom{i}{s})_{i=0}=1[t=s]$ modulo two. The first $T$ steps cost $u-2$ and leave the spike at $h_*$. Each later height $h$ lasts $T n_h$ rows, with an extra $T/2$ for $h_*$ and four extra rows for the final three. All ordinary cells are binary, so the computation indeed follows a strict winner all the way.

On the top row a nonconstant interval with difference gcd at least three cannot include two differing adjacent ordinary entries. Its only possibility is the spike and its neighbor, since $z_0=1$. This has $q=E-v_0>E/2$. At positive depth the only nonconstant positive intervals contain the spike and an adjacent run of ones. At spike height $h\ge4$ these have $q=h-1>h/2$. Hence $B=0$. The length of the run of ones is exactly the number of rows the next height survives. After one difference its first $l-1$ entries become zero for a run of length $l$, and the first following zero in the old row creates a one at site $l-1$ in the new tail. If the run exhausts the tail, the new height survives to the apex. The full interval passes the odd Pascal test because the spike is its only high mark. Thus its score is $hl=\Theta(D_0 T)$ during the prescribed descent, with earlier scores at most $O(D_0 T)$. In particular $A=\Theta(D_0T)=\Theta(N/\log G)$. This proves the logarithmic loss in (1) is necessary in general even for a single straight winner and no second-class intervals.

### Mismatches on every short interval and gcd on every shallow cut

**PROVED for these models.** For every $1\le P\le T/16$ every interval of at least $128P$ valid starting sites has $\gg |I|$ parity disagreements at shift $P$, with an absolute implied constant. This is simultaneous for all $P\le N^{1-\delta}$ for each fixed $\delta>0$ at sufficiently large $N$.

For the Thue–Morse signs $f(i)=(-1)^{\operatorname{popcount}(i)}$ let $\gamma_m(a)$ be their cyclic mean product at shift $a$ on $m$ positions, for $m$ dyadic. Then
$$
 \gamma_m(2a)=\gamma_{m/2}(a),\qquad
 \gamma_m(2a+1)=-\tfrac12\big(\gamma_{m/2}(a)+\gamma_{m/2}(a+1)\big).
$$
This follows by separating even and odd positions. For $m\ge4$, $|\gamma_m(a)|\le1/2$ except for the shifts $0,m/2$ modulo $m$. To see the induction, $\gamma_m(0)=1$, $\gamma_m(m/2)=-1$, and $\gamma_m(1)$ lies in $[-1/2,0]$ by the recurrence from $m=4$. At an odd shift with a neighboring exceptional index, use this last fact and $\gamma_m(m/2\pm1)=-\gamma_m(1)$. Thus at a nonexceptional shift each answer, agreement or disagreement, occurs at least $m/4$ times.

For a given $P$, take $L$ the least power of two at least $\max(64,16P)$, so $L\le T$ and $L\le64P$. Each aligned block of $L$ ordinary entries has phase equal to a constant XOR the lower $L/8$ Thue–Morse bits stretched by eight. Write $m=L/8$. Choose a residue $s\bmod8$ for starting sites such that $a=\lfloor(P+s)/8\rfloor$ is positive and at most $\lceil m/16\rceil\le m/8$. This is possible by rounding upward. On that residue class the two phases compare at shift $a$ in the smaller word. Discard at most $a$ wrapping positions. At least $m/8$ disagreements and as many agreements remain. The alternating term of $v_i$ may complement the answers without affecting this lower bound. Packing aligned blocks inside the tested interval gives the assertion, allowing the single spike pair to be dropped.

Consequently at $1\le d<T/16$ every row-$d$ interval of length at least $300(d+1)$ has gcd one. If it lacked a bulk one then, apart from a possible edge, the entire corresponding cut would vanish. In parity it would be killed by $\Delta^d$ and hence by $\Delta^Q=1+S^Q$ for the least dyadic $Q\ge d$. The forbidden equalities would hold at shift $Q$ on at least $128Q$ starting sites. At $d=0$ the conclusion follows from adjacent ordinary entries differing by one except at isolated sites.

So even a positive density of mismatches on intervals proportional to the shift need not suffice. The number of paid rows of the straight path is only $O(\log N)$. Each power of two can have a large spatial effect without paying again on nearby dates.

## Finite checks

**FINITE-EXACT.** Run `python3 -B gilbreath_cascade.py` in this directory with NumPy. The [checker](gilbreath_cascade.py) tests (1) on all 55,986 positive tapes of lengths 1 through 6 with entries at most 6, for both $b=2,3$. It verifies the cyclic correlations through $m=4096$. At $(u,W)=(6,15),(7,15)$ it computes the actual binary tail and spike trajectory through the last row. The tuples $(N,G,A,B,\text{apex})$ are $(37893,300,27744,0,3)$ and $(90501,345,63936,0,3)$.

On the first $N$ actual half-gaps after 3 the checker scans every interval for $b=3$ until $T_2$. Later intervals cannot qualify. The last column gives $(r,i,d,m,q)$ for a maximizer of $A$, with indices starting at zero.

| $N$ | $T_2$ | $A$ | $B$ | Maximizing interval |
|---:|---:|---:|---:|---|
|256|14|18|7|$(5,212,2,1,8)$|
|1024|28|70|8|$(2,727,7,1,9)$|
|4096|50|100|10|$(14,3366,5,1,19)$|
|16384|58|171|15|$(5,10814,9,1,18)$|
|65536|94|216|17|$(15,23280,8,1,26)$|

These maxima include intervals away from the chosen paths. Their scores can exceed the observed cooling time. Restricting to actual payments on the selected winner per band is a smaller sufficient test.
