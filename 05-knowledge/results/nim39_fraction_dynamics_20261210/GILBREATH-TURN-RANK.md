# Every path pays in odd siblings or in turns at odd cells

**PROVED, unconditional.** Index the odd primes from $p_0=3$. Form the absolute-difference triangle on $g_i=(p_{i+1}-p_i)/2$. At depth $t=n-1$ and column $x$, follow **any** path back to one of its $n$ source gaps. Let $H$ count odd skipped siblings, $T_o$ count changes of direction at odd active cells, and $J$ count those changes at which the skipped sibling is odd. Then
$$
 C=H+T_o-2J
$$
tends uniformly to infinity as $n\to\infty$ for each bounded set of columns $x$. Below we give a recursive rate with a growing range of $x$, robust to edits. The bound is independent of the location of the source, including the moving middle.

**FINITE-EXACT input, permanent consequence.** For $0\le x\le16\,384$ and every $t\ge268\,599\,296$,
$$
 H+T_o-2J\ \ge\ 8192.
$$
For a positive integer winner with source $s$ and apex $h$, this gives
$g_s-h+T_o-2J\ge8192$. Every turn at which the **smaller** parent is odd and the active cell is odd actually *subtracts* a unit from the usual odd-skip count. Only a turn retaining an odd parent and skipping an even one can help avoid a payment.

The starting point is [the shifted Pascal representation](../../../research/gilbreath_retarded_pascal_pulses_and_joint_prime_phase_tolls_20261214.md). It charges every right deletion, so many consecutive right deletions can exhaust the bound. The [stitched reading](../../../research/gilbreath_terminal_row_stitched_lucas_rank_20261214.md) exploits a narrow range of shifts. Here we change the interpolation nodes, use both directions and retain the sign of the upper binomial argument. The [counterfeit winner](WINNER-BOARD-TOLLS.md) explains the need to keep turns distinct from costs.

## A one-step delay gives an exact interpolation formula

**PROVED on arbitrary binary words.** Write $f_i=(p_{x+i}-1)/2\bmod 2$ for $0\le i\le n$ or use any word of that length. The gap row is $\Delta f$ over $\mathbb F_2$, where $\Delta f_i=f_i+f_{i+1}$. Absolute differences give this same rule modulo two at every depth.

Reflect the word and path together if needed so the first deletion is left. Before each deletion let $[l_k,v_k]$ be the remaining interval of gap indices, $v_k-l_k=k$, starting with $[0,n-1]$. Let $d_k=0$ for deleting the left end and $1$ for deleting the right, $k=n-1,\ldots,1$. Include the last singleton $k=0$, and set $v_n=n-1$, $d_n=0$. Define
$$
 a_n=\Delta^n f_0,\qquad a_k=\Delta^k f_{l_k+d_{k+1}}\quad(0\le k<n).
$$
For any integer $z$ put $B_j(z)=[u^j]\,(1+u)^z$ modulo two, using the formal power series for negative $z$. Then on **all** indices
$$
 f_i=\bigoplus_{j=0}^{n}a_j B_j(v_j-i).
$$

Indeed $\Delta_i^k B_j(v_j-i)=B_{j-k}(v_j-i-k)$, interpreted as zero for $j<k$. At the marked read $i=l_k+d_{k+1}$ and $j>k$, the upper argument is
$$
 v_j-v_k-d_{k+1}=\sum_{h=k+2}^j d_h \in [0,j-k-1].
$$
Thus the read kills every later column and returns one on its own. The top read also has this property. These $n+1$ functionals are dual to the displayed basis. The $j=0$ term is constant. The $j=n$ term is supported just at $i=n$. Any negative argument can be made nonnegative by adding a dyadic $P>2n$ without changing the read, since $(1+u)^P=1+u^P$. Consequently each interior term tests whether the bits of $j$ form a submask of a translate of $i$ or $-i$, even beyond the source.

At step $k$ the two children are $\Delta^k f_{l_k}$ and $\Delta^k f_{l_k+1}$. The skipped one has index $l_k+d_k$. The coefficient uses the **previous** direction $d_{k+1}$. It reads the skipped child on a straight step and the retained child on a turn. The two differ precisely when the active cell is odd. Counting the ones among $a_1,\ldots,a_{n-1}$ proves the formula for $C$. There is no charge for the first direction. The case $n=1$ has no steps and $C=0$.

**Sharpness.** For any prescribed path there are binary inputs with odd apex and every skipped sibling even. Set $a_n=1$, $a_k=1[d_k\ne d_{k+1}]$ at the internal indices and take either constant. Induction down the path keeps the active bit one and the skipped bit zero. Alternating paths then have $C=n-2$ for $n\ge2$ and $H=0$. The same path is a strict winner on the binary gap tape, with apex one. This is the precise failure of dropping the turn term in this interpolation. It does not exhibit a prime violation.

## A prime rectangle common to every endpoint and direction

Take $B$ dyadic. Sample consecutive interior **prime labels** on a rectangle of width $B$, starting anywhere inside $[x+1,x+n-1]$ so the whole rectangle fits. Each term $B_j(A\pm(Bu+v))$ has matrix rank at most two over $\mathbb F_2$. Split according to the carry or borrow from the column $v$ into the higher bits. In either case the submask test factors into one bit test on $u$ and one on $v$, with the case gate absorbed on the column side. The two orientations cost the same. The top impulse misses the rectangle even after reflection. As in the [differenced rank method](../../../research/gilbreath_differenced_stitched_rank_4096_permanent_terminal_bound_20261214.md), XOR consecutive rows to kill the constant. The resulting rank is at most $2C$. Editing $E$ prime labels adds at most $E$ to this ceiling, since an edited cell has rank one before differencing.

For each line of the table take $B+9$ rows starting at absolute rank $B+1$ and put $m=B+(B+9)B$. The entire panel is interior whenever $0\le x\le B$ and $t\ge m$. The ranks in the table therefore prove the floors for **all later depths**, with no upper cutoff.

| $B$ | $m$ | $p_m$ | differenced rank | $C$ at least |
|---:|---:|---:|---:|---:|
|8|144|839|8|4|
|16|416|2887|16|8|
|32|1344|11113|32|16|
|64|4736|45737|64|32|
|128|17664|196087|128|64|
|256|68096|856649|256|128|
|512|267264|3758137|512|256|
|1024|1058816|16461097|1024|512|
|2048|4214784|71747681|2048|1024|
|4096|16818176|311049061|4096|2048|
|8192|67190784|1341207547|8192|4096|
|16384|268599296|5753759507|16384|8192|

**FINITE-EXACT.** [Binary checker](gilbreath_turns.py) enumerates all 349,524 word/path pairs for $1\le n\le9$. [Rank checker](gilbreath_turn_rank.cpp) uses a segmented odd sieve and packed binary elimination. Run in this directory.

~~~sh
python3 -B gilbreath_turns.py
c++ -O3 -std=c++17 gilbreath_turn_rank.cpp -o /tmp/turn_rank
/tmp/turn_rank 16384
~~~

The first row of the table uses eight columns. These are rank blocks of prime signs, a different observable from the [knight probes on the Pascal board](KNIGHT-RANK-SEVEN.md). Reordering the latter along a tour recovers parity information but does not decide which parent is larger.

## An unconditional recursive rate, including edits

Here is a quantitative replacement for the subsequence argument of [bounded Lucas pulses](../../../research/gilbreath_bounded_lucas_pulses_compactness_prime_obstruction_20261214.md) and [prime signs versus bounded banks](../../../research/hardy_gilbreath_prime_signs_escape_every_bounded_lucas_pulse_bank_20261214.md). It permits both directions and unrelated translations. The thresholds are enormous. The practical bounds above use no analytic constants.

**PROVED.** The following recursion uses no fitted constants. For all sufficiently large integers $K$ it gives $T_K$ such that
$$
 n\ge T_K,\quad 0\le x\le K
 \quad\Longrightarrow\quad C>K
$$
simultaneously for all paths, even after at most $K$ individual edits to the binary prime labels before forming gap parities. Thus one can take the largest $K$ with $T_K\le n$ for all sufficiently large $n$. This is an asymptotic lower bound. No numerical onset for the qualifier on $K$ is claimed.

Write $\lceil z\rceil_2$ for the least power of two at least $z$. For a dyadic period $D\ge1$ and integer $L\ge0$ set
$$
 A(D)=2^{2^{(K+D+5)^2}},\qquad
 F(0,D,L)=\lceil A(D)^2(K+L+2)\rceil_2.
$$
For $1\le k\le K$ start at $D_0=D$, set $b=1+\lceil\log_2(2K A(D))\rceil$ and, for $0\le i<b$, iterate
$$
 U_i=F(k-1,D_i,L),\qquad
 V_i=F(k-1,D_i,U_i),\qquad D_{i+1}=V_i.
$$
Use $F(k,D,L)=\max(D_b,F(0,D,L))$ and $T_K=F(K,1,K+1)$. Each recursion call reduces $k$ and all the intervals used below have increasing endpoints.

**Arithmetic input.** On $[L,R)$ in absolute prime ranks, for $R\ge F(0,D,L)$, every $D$-periodic binary template disagrees with the true labels at least $R/A(D)$ times. Indeed use [Maynard, Dense clusters of primes in subsets, Theorem 3.3](https://arxiv.org/pdf/1405.2593#page=3) with $q=4$, fixed $\epsilon=1/2$, $m=D$ and prime cutoff $p_{\lfloor R/2\rfloor}$. For either reduced class one gets $\gg R\,8^{-\exp(cD)}$ starts of $D+1$ consecutive primes of that class, with absolute $c$. The uniform range $D\le c_\epsilon\log\log p_{\lfloor R/2\rfloor}$ holds by the choice of $R$ once $K$ is large, uniformly in $D$. Choose the class opposite to the bit at one fixed phase of the template. Ignore starts before $L$. Each remaining run lies below $R$ and contains an error. A site serves at most $D+1$ starts. For sufficiently large $K$, the run lower bound exceeds $2(D+1)R/A(D)$ uniformly in $D$, and $L\le R/A(D)^2$. This proves the claim. No assertion on the distribution of nonconstant prescribed prime patterns is needed.

**Eliminating a pulse.** Inductively the true word on $[L,F(k,D,L))$ cannot be matched, up to $K$ errors, by a $D$-periodic background XOR at most $k$ tests
$$
 1[\,j\text{ is a binary submask of }a\pm h\,]\qquad(h\text{ the absolute rank})
$$
with arbitrary independent $j\ge0$, shifts and signs. Make all arguments nonnegative by a sufficiently large dyadic translation. The base case follows from the arithmetic input.

Put $R=F(k,D,L)$. In a putative fit the union of test supports has size at least $R/A(D)-K\ge R/(2A(D))$. A test with $s$ marked bit **values** $1,2,4,\ldots<R$ in its mask has at most $R/2^s$ hits, by reduction modulo the dyadic $R$ on a rank interval of length at most $R$. So some test has $s\le\log_2(2K A(D))$. One of the $b$ disjoint ranges $[D_i,V_i)$ contains no marks of this test.

On $[L,V_i)$ that test is a $D_i$-periodic low part times a gate on the integer quotient of $a\pm h$ by $V_i$. The quotient changes at most once. On at least one of $[L,U_i)$ and $[U_i,V_i)$ the gate is constant. Absorb this test into the background there, since $D\mid D_i$. Either interval contradicts the induction hypothesis for $k-1$, with its own left endpoint. This proves the exclusion.

Finally the interpolation of any path on the edited word would furnish a constant and $C$ tests on $[K+1,T_K)$, inside the common interior. A fit with $C\le K$ is impossible. This proves the rate.

## What has to be paid in integers

The exact correction is local. A turn at even active height changes nothing. A turn of an odd active winner with even sibling creates a unit of $C$ that might cost **zero** in integers. If that sibling is positive, it is at least two, so the actual payment already covers the unit. Consequently, with $Z$ counting only turns of **odd active height with zero sibling**, every positive winner satisfies
$$
 \text{total payment}+Z\ \ge\ C.
$$
In particular any wall violation of height at least two in the largest certified range would need $Z\ge8194-g_s$. The alternating binary example has one such event at every turn. The [Nim weights and actual four-cone comparison](NIM-TURN-MISMATCH.md) quantify how many mismatch bands a single step can serve. The remaining target is an arithmetic bound on unpaid turns relative to the source gap, or a way of charging them to nearby positive losses. Neither a logarithmic integer toll on every path nor $x\ge3t$ follows here.
