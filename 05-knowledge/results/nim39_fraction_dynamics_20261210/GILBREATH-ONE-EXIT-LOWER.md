# One payment from a single site can reach logarithmically many runs

**PROVED on nonnegative integer tapes.** The [doubling bound on one ray](GILBREATH-EXIT-MERGERS.md#two-exits-and-a-doubling-condition) has asymptotically sharp leading constant even for **one actual starting site**. At infinitely many depths $T$, a single five feeds at least $(1-o(1))\log_2 T$ separate four-runs on a word in $\{1,4\}$. All these fours pay exactly once on the same ray, each dropping from five to four. The specified word has no zeros, so all separations are genuine strings of ones. The construction works with $e+1\to e$ for every integer $e\ge2$.

The construction is synthetic. The initial tape is $T$ ones followed by $T$ entries in $\{0,e+1\}$, the first an $e+1$. First we construct the runs at terminal height two, where parity suffices. Then we choose the parameters to make their ancestry coincide. Finally a second dyadic calculation lifts the result to four and beyond. This gives a lower bound for an arbitrary cut, with no assertion that the initial row consists of prime half-gaps.

## Control of the exit

Use $D a_i=|a_{i+1}-a_i|$ with columns starting at zero and put $x=T-1-i$. Distance $x=0$ is the fixed left exit of the core, and $x>0$ goes out to the left. Set local time zero **after** the first global difference. At this time the exit value is two and the exterior entries are zero. For any prescribed boundary word $b_0,\ldots,b_{T-1}$ in $\{1,2\}$ starting at two, the core can be chosen so the values at $x=0$ are exactly $b_t$.

Indeed let $d_0=1$ and $d_t=1[b_t\ne b_{t-1}]$ for $t>0$. The required core, divided by three, has entries $c_i=\bigoplus_{j\subseteq i} d_j$ for $0\le i<T$, where inclusion denotes binary submask. Its successive edge bits are $d_t$ because applying the same submask transform twice gives the identity modulo two. Each intermediate interval of submasks has even size except a singleton. Absolute differences on the core agree with this binary rule after division. The right parent at the boundary is $3d_t$ when forming $b_t$, so the boundary either stays fixed or exchanges one and two. Each $1\to2$ toggle therefore has actual parents $(1,3)$ and pays one. The retained three can only have paid zero on the core.

## Recursive spacing

Start with $m_0=0$ and boundary word $(2)$. Suppose the distances $m_0,\ldots,m_j=m$ and a boundary word of length $m+1$ are given. Set
$$
 P=\text{least power of two strictly greater than }m,\qquad
 n=m+P+1,\qquad m_{j+1}=n.
$$
Use the following word of length $n+1$.

* Start with $b_0=2$.
* For $1\le t\le m+1$, put $b_t=2-(\binom m{t-1}\bmod 2)$.
* Keep $b_t=2$ from $m+2$ through $P+1$ inclusive.
* Starting at time $P+1$, use the preceding word, sharing its initial two with the end of the constant segment.

With $T=n+1$, the final twos are at precisely the prescribed distances, once each. The two outermost distances $m,n$ have $P$ ones between them. The nearer two is created with exactly $P-1$ steps remaining, just inside the [low-bit payment deadline](GILBREATH-EXIT-MERGERS.md#the-low-bit-of-the-intervening-run).

### Why the recursion works

Write $a_{t,x}$ for the exterior value at local time $t$. For $x\ge1$ it is $|a_{t-1,x}-a_{t-1,x-1}|$. All exterior and boundary values stay in $\{0,1,2\}$. The inductive statement allows the starting exterior through $x=n$ to be **any even word** in this alphabet. It requires the desired readings and paid ancestries only at distances $x<n$. At the outermost application the actual starting exterior is zero, so $x=n$ is supplied by the initial paid two moving out through zeros.

For $1\le x<t$ the parity at $(t,x)$ is
$$
 [z^{x-1}]\sum_{s=1}^{t-1}(b_s\bmod 2)(1+z)^{t-s-1}.
$$
A pulse on the boundary at time $s$ first enters the exterior at $x=1$ one step later, then follows the binary Pascal rule. All initial values are even. At $t=m+1$ the polynomial is
$$
 \sum_{i=0}^{m-1}\binom mi(1+z)^{m-1-i}=\frac{z^m+1}{1+z}
 \quad\text{over }\mathbb F_2 .
$$
Hence $x=1,\ldots,m$ are all ones, as is $x=0$. At $t=m+2$ all $x=1,\ldots,m$ are zero and the boundary has just paid to become two. At $t=n$ and $m+1\le x<n$, the later recursive pulses cannot contribute. The first $m+1$ pulses give the polynomial
$$
 \sum_{i=0}^{m}\binom mi(1+z)^{m+P-1-i}=z^m(1+z)^{P-1}.
$$
Every coefficient of degrees $m$ through $n-2$ is one, proving the intervening string.

To trace the two at $x=m$, replace the boundary after $t=m+2$ by a constant two. Only times through $n-m=P+1$ can influence this cell, and those times are unchanged. In this auxiliary evolution the values on $0\le x\le m$ after $r$ steps are $2(\binom r x\bmod 2)$. At $r=P-1$ the desired entry is two. Each positive comparison in this restricted evolution retains two against zero. Tracing the actual larger parent backwards must reach the boundary, where the two persists against zero to its birth at $m+2$. Thus this path has exactly the one payment specified above. At time $P+1$ all entries $1\le x\le m$ are even. The induction applies to the shorter word for $x<m$, including its actual boundary toggles. The initial word of length one has no interior claim. This proves the result.

### Size

Write $p_j=\log_2 P_j$, where $P_j$ is the power chosen at step $j$. Then $p_{j+1}=p_j+1$ except when $m_j=P_j-1$, in which case $m_{j+1}=2P_j$ and $p_{j+1}=p_j+2$. Between exceptions the deficit $P_j-m_j$ decreases by one per step. Immediately after an exception it resets to $2P_j$, tending to infinity. Hence exceptions have density zero, $p_j=j+o(j)$, and $\log_2(m_j+1)=j+o(j)$. There are $j+1$ runs at depth $m_j+1$.

## Making the exits come from one starting site

Fix $j\ge2$ and let $p$ be the least dyadic greater than $2j$. Use the same recursion for $j$ extensions but start at $m_0=p-j-1$ with a word of $m_0+1$ twos. Only distances $x\ge m_0$ are now specified. The induction applies unchanged with this inner cutoff. The powers and distances are
$$
 P_i=2^i p,\qquad m_i=P_i-j-1+i,\qquad T=m_j+1=2^j p .
$$
The terminal interval $m_0\le x\le m_{j-2}$ has $j-1$ twos separated by ones. We prove that each traces back to core site $T/2+1$, with core indexing starting at zero. Since $\log_2 p=O(\log j)$ this gives the claim.

For $i<j$, the boundary payment supplying $m_i$ occurs at local time $T-P_i$. Indeed its age is $P_i-1$ when first constructed and subsequent extensions preserve that age. The retained three is therefore the edge bit of the core at depth $T-P_i$. We need to track which actual initial bit supplied each of these readings.

### A sparse initial core

In the prefix of core bits indexed from $0$ through $T-p$ inclusive the ones are exactly at
$$
                  s_l=T-T/2^l+l,\qquad 0\le l<j.                     \tag{1}
$$
To see this, the drive bits $d_t$ must be the Pascal transform of (1) on the same prefix. Consider a block
$$
 t=T-2Q+u,\qquad Q=T/2^{a+1},\qquad 0\le u<Q,\qquad 0\le a<j.
$$
Only $s_l$ for $l\le a$ can contribute. Their high bits are submasks of $T-2Q$ and their low bits are $l<Q$. Their total Pascal contribution is
$$
 \sum_{l=0}^a\binom ul=\binom{u-1}a\pmod 2
$$
by Pascal cancellation, with value one at $u=0$. At the extra endpoint $t=T-p$ only $s_0$ contributes since $t$ is a multiple of $p$.

Now read the drive from the boundary recursion. Each extension with parameter $P=Q$ toggles at relative times $r=1,\ldots,Q+1$ according to $\binom{m+1}{r-1}\bmod2$, by taking consecutive XORs of its prescribed bits, including its initial zero parity. In the full word this extension starts at time $T-2Q+a$ and has $m+1=Q-a-1$. When $u>a$ it gives
$$
 \binom{Q-a-1}{u-a-1}=\binom{u-1}a\pmod2 .
$$
Indeed one may remove $Q$ in the upper argument for orders below $Q$ by $(1+z)^Q=1+z^Q$, then use negative binomials. When $u\le a$ and $a\ge1$, the previous outer extension, with power $2Q$, gives $\binom{2Q-a}{2Q+u-a}$, one precisely for $u=0$. This also supplies the endpoint $t=T-p$ by using that last formula at $a=j,u=0$. The initial $d_0$ is one. Thus all prescribed edge bits agree, proving (1) by invertibility.

### Following the actual larger parents

After $a$ successive dyadic steps of sizes $T/2,T/4,\ldots,T/2^a$ the time is $T-T/2^a$. Use only the surviving prefix from (1), of length $T/2^a-p+1$. For $0\le a<j$ its ones have labels $0\le l<j$ at positions
$$
 x_l=
 \begin{cases}
 l,& l\le a,\\
 T/2^a-T/2^l+l,& l>a .
 \end{cases}
$$
Indeed the next dyadic step of size $Q=T/2^{a+1}$ takes the XOR at offsets zero and $Q$. The first block stays in place and every later mark moves left by $Q$, extending the first block by one. The final step of size $p$ leaves only column zero.

For each surviving mark $l$ its **actual source label** after $a$ steps is at most $\max(1,l-a)$. This holds initially. A mark already in the consecutive block can only draw from this block, since the next mark, if present, lies at $Q+a+1$. The new mark $l=a+1$ comes from its previous position at the far endpoint of its window, with previous source label at most one. For $l>a+1$, the old mark at the far endpoint has its preceding mark at distance $T/2^l+1\le Q$. It cannot itself supply the output by larger-parent descent. It would have to move left at every step, but at that precise distance the two marks meet and cancel, with zero interior between them on the old row. More explicitly, the binary difference reading of that window has only two nonzero inputs at its endpoints and both endpoint coefficients are one. Thus the output can draw only from a smaller previous label, which proves the induction.

Consequently the edge at time $T-T/2^a$ has source label at most one. For $a\ge2$ the preceding dyadic step starts with adjacent ones at positions zero and one. Their difference is zero, so the initial site zero, which could reach the edge only by staying there at every step, is excluded. The actual source is therefore $s_1=T/2+1$. Taking $a=j-i$ proves the assertion for every $0\le i\le j-2$. The outer two marks were deliberately left outside this terminal interval.

## Raising the terminal height to four and beyond

In the single-site family replace every three on the initial core by $e+1$ and every boundary two by $e$, where $e\ge2$. The core bits still evolve by binary Pascal, and the boundary still toggles whenever the incoming bit is one, since $|(e+1)-1|=e$ and $|(e+1)-e|=1$. Thus the actual core origins are unchanged. It remains to prove that the exterior gives the right word with the same one-payment histories. Parity alone would not suffice.

Consider the extension from $m=m_i$ to $n=m_{i+1}$, with $P=P_i$ and $r=P-m-2=j-i-1\ge0$. Reset the local clock for this extension. At time zero its exterior through $x=n$, including the boundary, has values $e(\binom r x\bmod 2)$. For the outermost extension $r=0$ by construction. We will obtain the next initial row with $r$ increased by one.

Use an auxiliary zero tape marked by $e$ at $x=0$ and $e+1$ at $x=-r-1$. Read it at depth $r+t$ for extension time $t$. Its exterior at time zero agrees with the stated data, since the larger mark has not yet entered. At the next updates its incoming neighbor at $x=-1$ is determined by the larger mark alone. It toggles the boundary at time $t\ge1$ precisely when $\binom{r+t-1}r$ is odd. The accumulated toggle parity is
$$
                   \binom{r+t}{r+1}\equiv\binom m{t-1}\pmod2
                   \qquad (1\le t\le m+2).
$$
The congruence follows by reflecting the lower order $t-1$ to upper argument $-r-2$ and adding $P$, since $t-1<P$. Thus the auxiliary evolution agrees with the prescribed boundary through $t=m+2$.

At $t=m+1$ the auxiliary depth is $P-1$. Every width-$P$ window ending at $0\le x\le m$ contains both marks. By the [two consecutive heights identity](GILBREATH-DYNAMIC-BREAKS.md#two-consecutive-heights-anywhere-in-a-dyadic-cut), every such reading is one. The next positions $m+1\le x<P$ contain only the mark $e$ and read $e$, and all further positions read zero. At $t=m+2$, the exterior through $n$ therefore has exactly three marks,
$$
                   (0,e),\quad(m+1,e-1),\quad(P,e).
$$
The first is the new paid $e$. For the remaining $P-1$ steps we can use this three-mark tape padded by zeros, when reading $x\ge m$. In fact its boundary stays at $e$, and the prescribed boundary does too through time $n-m=P+1$, the last time which can affect these readings. The width-$P$ window for $x=m$ sees only the first mark. Its value is $e$ and its winner travels through zeros back to that paid mark. For each $m+1\le x\le n-1$ the window contains $e-1$ and exactly one mark $e$, so the same identity gives one. The outermost endpoint $n$ still receives the initial $e$ by moving straight out through zeros.

At $t=P+1$ the three-mark tape has evolved $P-m-1=r+1$ steps. On $0\le x\le m$ only the first mark contributes, giving the required next initial row $e(\binom{r+1}x\bmod2)$. This proves the recursion through the specified inner endpoint, including actual payment dates. In particular the logarithmic example can be followed by the literal $\{1,4\}\to\{0,3\}$ transition.

## One actual positive stage ending at three

At $e=4$ extend the specified interval to $[m_0,m_0+D]$ in distance coordinates, where $D=P_{j-2}$. The new endpoint lies strictly between $m_{j-2}$ and $m_{j-1}$, since $m_0=p-j-1\ge1$ and $m_{j-2}-m_0=D-p+j-2<D$. The endpoints are four and one. On this interval subtract one and divide by three. After the first absolute difference, evolution in these units is binary Pascal. At dyadic depth $D$ the XOR uses only the two endpoints and gives one, hence the original apex is three.

Every later row strictly before that apex consists of zeros and threes. If one such row were fully positive it would be constant and the apex would vanish. Thus this very interval is the [last positive base](GILBREATH-POSITIVE-RECORDS.md) of a three. Every possible boundary four, including the one picked by the actual winner, comes from the same five. The total loss through the entire construction is exactly two on the selected winner, regardless of the number of separate four-runs. This does not supply the prime rank constraint or a prime counterexample.

## Exact probes

**FINITE-EXACT.** Run `python3 -B gilbreath_one_exit_lower.py` in this folder. The [checker](gilbreath_one_exit_lower.py) constructs the initial word by the inverse Pascal transform, performs integer comparisons on its entire triangle through depth $T$, and records actual source positions, payment counts, dates and both parents. For the first construction at levels $0$ through $8$ the depths are $1,3,8,17,50,115,244,501,1014$. The single-site construction is tested at $e=4$ for $j=2,\ldots,7$, through depth $2,048$, and at $e=2,3,6,33$ for $j=2,\ldots,6$. At depth $2,048$ all six specified fours come from site $1,025$ of the core. The two additional outer fours come from site zero.
