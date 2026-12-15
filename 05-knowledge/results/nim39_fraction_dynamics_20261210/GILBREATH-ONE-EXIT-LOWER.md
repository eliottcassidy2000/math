# One payment from a common core can reach logarithmically many runs

**PROVED on nonnegative integer tapes.** The [doubling bound on one ray](GILBREATH-EXIT-MERGERS.md#two-exits-and-a-doubling-condition) has the right logarithmic order for a common interval of multiples of three. At infinitely many depths $T$ a single such interval feeds at least $(1-o(1))\log_2 T$ separate two-runs on a word in $\{1,2\}$. All these twos pay exactly once on the same ray, each dropping from three to two. Their starting sites may differ. The final word has no zeros, so all separations are genuine strings of odd sites.

The construction is synthetic. The initial tape is $T$ ones followed by $T$ entries in $\{0,3\}$, the first a three. This gives a lower bound for the uniform common-core problem, with no assertion that the initial row consists of prime half-gaps. The test uses terminal height two.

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

## Exact probes

**FINITE-EXACT.** Run `python3 -B gilbreath_one_exit_lower.py` in this folder. The [checker](gilbreath_one_exit_lower.py) constructs the initial word by the inverse Pascal transform, performs integer comparisons on its entire triangle through depth $T$, and records actual source positions, payment counts, dates and both parents. For the nine levels $0$ through $8$ the depths are $1,3,8,17,50,115,244,501,1014$. At the last level the nine twos come from four distinct sites in the same core. Six trace to its site 524, with offsets numbered from zero. A general lower bound for a single prescribed site would require control of these positions in addition to the pay dates.
