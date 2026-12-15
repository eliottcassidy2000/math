# Every even first failure has a height-three model on the same winning route

**PROVED for integer difference triangles, including the consecutive primes.** Cut at the start of the last constant stretch before an even first wall failure. One can replace the cut by a word bounded by three, preserving every earlier wall reading below the cut and the **exact directions and payment dates of the selected winner** from the cut down. The new failure has height two. This does not reconstruct any of the rows above the cut.

At width $u$ the bounded model has $3^{u-1}$ viable integer states and exactly $2^u-1$ distinguishable parity states. The hidden choices have an exact erasure law. There is also a test on the parity of a **single column** of the original unbounded triangle. A first failure forces the final position of a prescribed walk on the binary cube to be new. A driver word forcing failure for all starting states has shortest length of order $2^u$, and exactly $2^u-1$ positive drivers suffice if waiting is free.

The [binary prefix constraint](GILBREATH-BINARY-PREFIX.md) supplies the marked column, and the [four-payment example](GILBREATH-RETIMED-SIX.md) supplies a hostile two-column control. Earlier [cap-three wall fibers](../../../research/gilbreath-cap-three-wall-fibres-record-zero-runs.md) classify marks for a fixed wall. Here the right input varies, and the retained data include the route, the integer memory and the time of the first forced failure.

## From an unbounded triangle to a strip

Write $A(0,i)=g_i$, $A(t+1,i)=|A(t,i+1)-A(t,i)|$, $W_t=A(t,0)$ with $g_0=1$ and all entries nonnegative integers. For primes take successive half-gaps from 3. Suppose $W_n=h\ge2$ is the first nonbinary wall entry and $h$ is even. Let $s<n$ be the last earlier one, $u=n-s$, $X=h+1$. The [last-one identity](GILBREATH-FIRST-FAILURE.md) gives
$$
                 A(s,0..u)=(1^u,X).
$$
The winner is followed backwards by choosing the larger parent. Forward along that path, the smaller parent is the payment. Take any $j\le s$ from which the winner of $(s,u)$ has stayed at $X$. The [route gcd identity](GILBREATH-ROUTE-GCD.md) and the neighboring marker give
$$
 X\mid A(t,i)\quad (j\le t\le s,\ u\le i\le n-t),\qquad
 A(t,u-1)\equiv\pm1\pmod X.
$$
In particular the $u$ wall entries starting at any $t\in[j,s]$ cannot all be zero. Triangular inversion would force the entire length-$u$ prefix in row $t$ to vanish.

Make the following replacement at row $j$.

1. From column $u$ onward use $3(A(j,i)\bmod2)$.
2. In columns $0,\ldots,u-1$ choose any vector $a\in\{0,1,2\}^u$ with the original parities, last coordinate nonzero and first nonzero coordinate equal to one.

Such an $a$ exists. With $p=a\bmod2$ the next $u$ wall parities are
$$
      b_r=\bigoplus_{i\subseteq r}p_i\qquad(0\le r<u),            \tag{1}
$$
where inclusion is on binary digits. This lower triangular Pascal map is invertible over $\mathbf F_2$. The original block of $u$ readings is binary and nonzero, so its inverse $p$ is nonzero. Use zeroes before the first one of $p$, put one at every odd site and use two at the final site if even.

Here is why the replacement works. All entries in the right cone are now zero or three, determined by their original parities. Every comparison on the marked constant stretch had parents $X,0$ in some order. Since $X$ is odd this becomes $3,0$ in the identical order. The left side evolves by the strip analyzed next. It will reach $1^u$ at time $s$, preserving all wall values $W_j,\ldots,W_s$. The suffix then pays one into row $s+1$ and only zeroes afterwards, on exactly the original path. Thus the model preserves the **individual payments** below row $j$ as well as their dates and replaces only the last wall entry by two.

## The integer states and the binary shift

On a width-$u$ prefix $a$ the next state has entries
$$
 a'_i=|a_i-a_{i+1}|\quad (i<u-1),\qquad
 a'_{u-1}=|a_{u-1}-3e|,\qquad e\in\{0,1\}.
$$
Any finite driver word is possible in this model. Prescribe the raw suffix to be three times the inverse binary Pascal transform of the word, as in [strip control](../../../research/gilbreath_cap_three_adversarial_prefix_control_20261214.md). The driver at time $t$ is the current column $u$, which generally differs from raw site $u+t$.

Call a state viable if it lies in $\{0,1,2\}^u$, has nonzero last coordinate and first nonzero entry one. The first nonzero entry would itself reach the wall in fewer than $u$ steps, independently of the driver, so a first two is already doomed. Both drivers keep a viable state viable with exactly one exception,
$$
                   1^u\xrightarrow{\ e=1\ }0^{u-1}2.               \tag{2}
$$
Indeed the final coordinate stays one or two. If the state starts with zeroes, its first one moves one place left. If it starts with ones and the first different entry is zero or two, that change produces a first one. An all-one prefix gives (2) or $0^{u-1}1$. From (2) the wall receives a two after another $u-1$ steps, independent of all later inputs.

There are precisely $3^{u-1}$ viable states. Read them over $\mathbf F_3$ as the projective points with last coordinate nonzero, choosing from $a$ and $-a$ the representative whose first nonzero entry is one. In the affine coordinates $a_i/a_{u-1}$ for $i<u-1$, the two next points are negatives of each other, since the final entry toggles between one and two and the other outputs agree. At $1^u$ they coincide at the origin, and one sign gives (2). The marked sign at this point matters. Projectivizing alone loses the failure, and absolute differences still use the ordered integer representatives.

For the binary description read the word $b$ of (1). It ranges over the $2^u-1$ nonzero words. Each step shifts the word by one and appends a bit, and the two driver choices give different appended bits because the last coefficient in the next Pascal row is one. The only step reaching the zero word is (2). Thus every sequence of nonzero sliding $u$-bit windows is realizable. Distinct windows give distinct wall observations within $u$ ticks even without choosing the next driver. Equal windows give identical future wall observations up to first failure under any common drive, since the entire parity state agrees and the lethal transition is determined by it. This proves the state count for prediction.

This also completes the proof of the replacement. Every window from $j$ through $s$ is nonzero, so no earlier lethal transition occurs. At $s$ the window is $10^{u-1}$, giving $p=1^u$, hence $a=1^u$. The true $X$ at column $u$ supplies the final driver one. In fact **any** marked word starting with a nonzero $u$-window and meeting $0^u$ for the first time at its final window is realizable with this first failure. The upper rows of the original prime triangle are an extra restriction.

## The exact number of hidden bits after any drive

Fix a nonzero parity vector $p$ of length $u$ and vary its viable lifts. The free coordinates are precisely the zero bits strictly after the first one and strictly before the last site. Each has the independent alternatives zero and two. Apply a common driver word of length $t$, continuing the formula even if a future failure is already forced.

For each **interior** run of $l$ zeroes between ones in $p$ retain $(l-t)_+$ bits. For a **trailing** run of $l>0$ zeroes retain
$$
                    \min\{l-1,(l+q-t)_+\}                          \tag{3}
$$
bits, where $q$ is the number of initial zero drivers, taken as $t$ if all are zero. There are no bits from the initial zero run. If $R$ is the sum of these numbers, the possible final integer states are exactly $2^R$ in number, all with equal multiplicities.

To prove it, compare two initial lifts and write $d_i=(a_i-\widetilde a_i)/2\bmod2$. Extend both by the same raw suffix in $\{0,3\}$ representing the drive. Extend $p$ by its parities and $d$ by zeroes. The extended parity word begins on the right with $q$ zeroes, followed by a one if $q<t$, by Pascal triangularity. For $0\le i<u$ the hidden difference after $t$ steps is
$$
 d_i(t)=\mathbf1_{p_i=\cdots=p_{i+t}=0}
                \bigoplus_{k\subseteq t}d_{i+k}.                   \tag{4}
$$
At the last coordinate both lifts always agree, so both sides vanish. At earlier coordinates an odd parent in the prefix is exactly one in both lifts. Its comparison with zero and two has the same output. When both parents are even, their half-values combine by XOR. For induction in (4), if one parent has surviving difference, its entire input interval was even. The other interval overlaps it and adds just one site. If that extra site is odd then the other parent is odd and kills the difference. Otherwise both intervals are all even and the ordinary Pascal recursion applies. This includes adjacent singletons at the first step, when the first interval is even and the other is the single extra site.

In a zero run the retained starts have to fit a window of length $t+1$ before the next one. At a trailing run the available length grows by $q$, but only its first $l-1$ sites are free. These are exactly the counts above. In each retained read the coefficient of the free bit at its start is one and all other coefficients lie strictly to its right. The resulting independent linear readings give the count and equal multiplicities.

For $u\ge3$ a first driver three at time $q$ therefore erases every hidden bit by row $q+u-1$, sharply for $p=10^{u-1}$. This is coalescence **within** a fixed parity state. Different initial parity vectors remain distinct under common inputs. With forever zero input the $l-1$ bits before a final even mark can persist indefinitely.

## When the actual prime prefix enters the bounded model

**PROVED with the inherited prime mismatch bounds.** Suppose $h=2$ and the **actual** readings in column $u$ from $j$ through $s$ are all zero or three. This holds for instance when the entire row-$j$ suffix is in $\{0,3\}$, as in a $\{1,4\}\to\{0,3\}$ transition. There is no cap assumption on the first $u$ entries. For each fixed $0<\delta<1$, with $j\le n^{1-\delta}$, the actual prefix enters the viable state space by row $n^{1-\delta/2}$ and stays there through $s$, for all sufficiently large $n$ in the following regimes.

* Unconditionally this holds for each fixed $u$. If also $j\le\exp((\log n)^\gamma)$ for some fixed $0<\gamma<1$, it holds uniformly when $2^u=O(\log\log n)$.
* **CONDITIONAL** on the [attained rightmost zero hypothesis](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md), it holds for $2^u=o(\log n)$.

First, safety gives $A(t,i)\le2^i$ for $t+i<n$ by inversion from the left, since $A(t,i+1)\le A(t,i)+A(t+1,i)$. Column $u-1$ has nonzero residue modulo three. Each incoming three decreases its value by three while above two. Once at one or two it stays there. Thus $\lfloor2^{u-1}/3\rfloor$ positive inputs suffice. After that, work from right to left. When column $i+1$ has settled below three, a value above two in column $i$ decreases at each positive neighbor until it too settles. Every $u-1-i$ consecutive readings of that neighbor include a positive one. Otherwise triangular inversion would give a zero in column $u-1$. Hence the additional time is at most
$$
    \sum_{i=0}^{u-2}(u-1-i)(2^i-2)_+\ \le\ 2^u.
$$
The early rows used here are far from the endpoint, so all these comparisons exist. Once the prefix is bounded by two, its first nonzero must be one at every time through $s$, by safety for the next $u$ readings.

For the required inputs use disjoint intervals of row times $[a,b)$ with $a>\max(j,u)$ and $b\le n^{1-3\delta/4}$. Absence of an odd reading in column $u$ forces gap-bit period at most $2a$ on $[u,u+b-1]$ by triangular inversion and dyadic raising, as in the [prime deadline](GILBREATH-BINARY-PREFIX.md). For $b=\lceil a^d\rceil$ and any fixed $d>1$ this contradicts the [power-band mismatch](../../../research/gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md) for large $a$. Since the drivers here are zero or three, each interval supplies a three. Starting at $\lceil2n^{1-\delta}\rceil$ and choosing $d$ sufficiently close to one gives arbitrarily many such intervals. Starting instead at $\lceil2\exp((\log n)^\gamma)\rceil$ gives at least $(1-\gamma)\log\log n/\log d-O_{d,\delta}(1)$ of them. Under the attained-edge hypothesis one can take $b=\lceil K a\rceil$ for a fixed large $K$ by the fixed-ratio argument in the same deadline note. This gives $\gg_\delta\log n$ inputs. In all cases the additional $2^u$ time fits the claimed deadline.

**A larger width when the cut starts early.** With the same bounded driver and each fixed small $\epsilon>0$, the conclusion also holds for
$$
 \begin{array}{ll}
 j+u\le(\log\log n)^{40/21-\epsilon} & \text{unconditionally},\\
 j+u\le(\log n)^{40/21-\epsilon} & \text{under the attained-edge hypothesis}.
 \end{array}
$$
Indeed let $M$ be the maximum of three and the first $j+u$ input half-gaps. At row $j$ this bounds the first $u$ columns by their exact supports. It continues to bound them since all incoming values are at most three. The same argument then needs at most $\lfloor M/3\rfloor$ positive drivers and at most $u^2 M$ additional steps. By the [prime-gap estimate used for the maximum cuts](GILBREATH-MAXIMUM-CUTS.md), $M\le(j+u)^{21/40+o(1)}$ for growing $j+u$. Thus $M=o(\log\log n)$ or $o(\log n)$ respectively, with bounded $j+u$ immediate. The intervals above supply enough drivers and the additional time is polylogarithmic. More generally it suffices to bound the height of the actual marker at row $j$ by the available number of threes times three, and leave time for the other columns to settle.

This is a statement about the actual prefix after a **specified** bounded driver starts. Divisibility of the right strip alone allows six or larger multiples of three and does not suffice for this argument.

## The test on one actual column

No cap is needed here. Let $p_t$ be the parity prefix in row $j+t$, $E$ the last unit vector, $J=I+S$ over $\mathbf F_2$ where $(Sp)_i=p_{i+1}$ and the missing last input is zero. Put
$$
 e_t=A(j+t,u)\bmod2,\qquad
 B_t=\bigoplus_{0\le k<t} e_k J^{-k-1}E .
$$
Then $p_{t+1}=Jp_t+e_t E$ and $p_t=J^t(p_0+B_t)$. For $m=s-j+1$ an even first failure requires
$$
                B_m=p_0,\qquad B_t\ne p_0\quad(0\le t<m).         \tag{5}
$$
Indeed $p_m$ corresponds to the $u$ even wall readings after $s$, while the earlier windows are nonzero. In the bounded model (5) suffices for the indicated first failure from a viable initial state. For the true prime strip it is only necessary.

The last address must therefore be **new**, a test requiring only the driver's bits. In polynomial language, for every $0\le r<m$,
$$
       (1+z)^u\nmid\sum_{k=r}^{m-1} e_k z^k\qquad\text{over }\mathbf F_2.   \tag{6}
$$
In fact $B_m=B_r$ says that this polynomial evaluated at $J^{-1}$ kills $E$. The powers of $J^{-1}+I=SJ^{-1}$ applied to $E$ have distinct leading positions up to power $u-1$, and the $u$th vanishes. Thus the minimal polynomial on $E$ is $(1+z)^u$. If $u$ is dyadic, (6) says every nonempty suffix has odd multiplicity in at least one class modulo $u$. More generally the final two ones, if there are two, cannot have separation divisible by the least dyadic $P\ge u$, since $J^P=I$. The [odd-support bound](GILBREATH-ODD-SUPPORT.md) instead tests spatial residue classes across a cut. Here the residues are **times** and multiplicities are taken modulo two.

## How long a prescribed drive forces failure on every prefix

For a fixed driver parity word of length $T$, exactly $2^u-|\{B_0,\ldots,B_T\}|$ initial viable **parity** states avoid a forced failure through wall time $T+u-1$. This follows from (2) and $B_0=0$. The same complete-coverage criterion characterizes drives guaranteeing some failure by that time even over **unbounded** initial heights with last entry nonzero modulo three and drivers arbitrary multiples of three of the specified parities. A hit gives an all-even state with nonzero last entry by the marker. Its first nonzero entry reaches the wall within $u-1$ more steps. If an address is missing, the bounded construction supplies a surviving example.

To cover every address one needs at least $2^u-1$ positive bits. This is exact when zeroes cost nothing. The directions $J^{-k-1}E$ repeat after $P$ steps, and the first $u$ form a basis. Indeed after multiplying by $J^u$ these are powers $J^{u-1}E,\ldots,E$, triangular in the shift basis. Follow a binary reflected Gray ordering in this basis starting at zero, waiting with zeroes until the required direction appears for each move.

Counting **all** steps, let $T_*$ be the shortest covering length. Then
$$
  2^u-1\le T_*\le 2P\,2^{u-\lfloor\log_2(u+1)\rfloor}<8\cdot2^u.
$$
For the upper bound put $d=\lfloor\log_2(u+1)\rfloor$. The first $u$ successive partial sums $h_1,\ldots,h_u$ of the basis directions form another basis. Choose a linear map to $\mathbf F_2^d$ sending these vectors onto all nonzero values, with repeats allowed. Its kernel has $2^{u-d}$ elements. Translates of $\{0,h_1,\ldots,h_u\}$ by these kernel elements cover the cube, since every syndrome occurs. Route to each center in a $P$-step block using the first basis, then take $u$ ones and wait to the end of a second $P$-step block. This realizes the entire translate and resets the direction schedule.

This is an adversarial control theorem, with a common word for **all** starting states. The [prefix-dependent control](../../../research/gilbreath_cap_three_adversarial_prefix_control_20261214.md) can use a different word for each state. A particular prime column could keep revisiting a strict subset for a long time. The bounded model forgets whether the normalized cut has the prescribed earlier rows, whether those rows lift to consecutive primes, and the actual heights of unrelated comparisons. In particular it preserves no information about payment amounts **before** $j$. Excluding the [retimed wheel](GILBREATH-RETIMED-WHEEL.md) or other cheap schedules on actual primes still requires arithmetic on that lift.

## Finite checks

**FINITE-EXACT.** Run `python3 -B gilbreath_ternary_strip.py` in this directory. The [checker](gilbreath_ternary_strip.py) takes all widths $1\le u\le7$, all nonzero parity states and all driver words of lengths zero through $u+1$. On the resulting **86,113** parity-state and driver pairs it checks the number and equal multiplicities of surviving integer lifts, continuing the memory calculation even after a lethal transition. It independently compares the set of initial parities that have taken a lethal transition with the nonzero addresses visited by the walk.

For every length $2$ through $8$ it also takes every synthetic tape starting with one and all remaining entries in $\{0,1,2,3,4,5\}$. Among **335,922** tapes it selects even first failures at the final cell and all cuts on the last constant stretch through row $s$, including $j=s$. It checks (5) on **2,977** cuts and compares wall readings, winner directions and exact payments for all **3,869** viable replacements.
