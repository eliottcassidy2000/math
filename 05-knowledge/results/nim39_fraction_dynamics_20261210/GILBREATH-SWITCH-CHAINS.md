# Three coordinates compress the switches of a Rule 90 path

**Sharpening.** The [ordered-prefix entropy bound](GILBREATH-PREFIX-ENTROPY.md) improves the exponent below to less than $0.883$. It uses the two-chain encoding here and a restriction on successive binary places.

**PROVED.** Strengthen [the sparse-peak error theorem (1)](GILBREATH-NIM-ENTROPY.md). Use $k=\lceil\log_2(d+1)\rceil$, $n=2^k$ and
$$
 \alpha=H_2(1/3)=\log_2 3-2/3=0.9182958\ldots,\qquad
 L_k=\binom{k}{\lfloor k/3\rfloor}.
$$
Here $H_2$ is binary entropy in bits. The amplification factor for a tape in $[0,H]$ within $M$ of a scaled binary tape having at most $s$ marks per $d+1$ sites satisfies
$$
 \boxed{\quad \log_2 F_s(d)\le C s L_k
       \ll s\,d^\alpha/\sqrt{\log d}\quad(d\ge2).\quad} \tag{1}
$$
More precisely one can choose $F_s$ to satisfy this and all bounds in the earlier note simultaneously by taking minima. In particular subexponential contrast works throughout
$s=o(d^{1-\alpha}\sqrt{\log d})$. For one peak a contrast $H/M$ tending to infinity permits depth of order
$$
 \left(\log(H/M)\sqrt{\log\log(H/M)}\right)^{1/\alpha}
$$
with a sufficiently small constant. Indeed choose $F_1 M<H/2$ in the earlier theorem. The comparison with the [aligned blocks](../../../research/gilbreath_four_step_spike_pascal_shadow_20261214.md) is asymptotic. The constant in (1) is not optimized.

### From paths to a pair of chains per peak

Use the exact max/sum path construction in [section 1](GILBREATH-NIM-ENTROPY.md). A zero in the binary prediction uses a fixed parent. Each one has two choices and is colored by one contributing input mark, with the same rule at every visit. On a backward path read in chronological order, record the entering directions only at times with a particular color $a$. Write
$$
       x=a-i,\qquad y=t-x,\qquad z=n-1-t
$$
at such a time $t$ and column $i$. The first two coordinates are nondecreasing along the path. Exactly one increases per time step. Since $x\mathbin{\&}y=0$, every one of the $k$ bits belongs to exactly one of $x,y,z$. Thus the $3^k$ Sierpiński addresses are literally ordered partitions of a $k$-element set into three named parts. The third coordinate is the unused part, not another independent input.

Mark a **switch** when the entering direction differs from the preceding recorded direction of that color. Use every other switch to make one chain and the remaining switches to make a second. Between two successive points in the same chain at least one recorded step of each direction has been taken, counting the later point's own step. Therefore
$$
                       x\uparrow,\quad y\uparrow,\quad z\downarrow
$$
**strictly** on each chain. This works for an arbitrary subsequence of the visits to the gasket. Interlacing colors and cancellations between translated masks require no independence assumptions.

The two chains and one final direction per color suffice to decode a path. Merge their switch times using $z$. Starting at the target, follow the fixed arc at every zero. At a predicted one take the stored direction of its color, then toggle that direction for the next backward visit of that color iff this node was a switch. Thus only a small subset of the orientation choices needs to be encoded. This is a bound on paths in the error calculation. The actual larger-parent tournament path in the integer problem need not be one of those paths.

### Counting chains without a logarithmic loss

A first bound on chain **length** is $3\sum_{j\le k/3}\binom kj$: at least one coordinate has weight at most $k/3$, and each coordinate is injective. Listing times individually would cost another factor $k$ in the exponent. The stronger fact is that the **number of chains**, including the empty one, is at most $2^{O(L_k)}$.

Group points by the three popcounts $(a,b,c)$ with $a+b+c=k$. Within each group, store the sets of values on just two coordinates, chosen to have the smallest two alphabet sizes among $\binom ka,\binom kb,\binom kc$. Ties have a fixed order. Each stored list can be sorted in its prescribed direction. Pair by rank and recover the remaining coordinate by subtracting from $n-1$. Finally sort all groups together by decreasing $z$. There is no permutation cost.

Let the smallest two alphabet sizes in a group be $U\le V$. The number of possible records is at most
$$
    \sum_{j=0}^{U}\binom Uj\binom Vj=\binom{U+V}{U}
    \le \left(e(1+V/U)\right)^U.
$$
To sum the logarithms, set $a_0=\lfloor k/3\rfloor$ and $r=a_0-\min(a,b,c)$. There are $O(r+1)$ ordered triples at this distance, since after subtracting $a_0-r$ from all three entries the sum is at most $3r+2$, with one entry zero. The lightest coordinate supplies the smallest alphabet. In fact all weights lie between $a_0-r$ and $k-(a_0-r)$. Thus
$$
       U=\binom{k}{a_0-r}\le 2^{-r} L_k .
$$
Also $\log_2(V/U)=O(r+1)$. For $r\le k/12$ the weights lie between $k/4-1$ and $k/3+2r+2$. A bounded ratio between adjacent binomial coefficients over this range suffices, with bounded small $k$ handled by a larger constant. For $r>k/12$ use $V\le 2^k$. Consequently the entire encoding costs
$$
 O\left(L_k\sum_{r\ge0}(r+1)^2 2^{-r}\right)=O(L_k)
$$
bits per chain. This proves (1) by counting paths and using Stirling's formula. The argument uses all three directions of strict order. An unmarked cloud of addresses cannot be reconstructed from the two projections this way.

### What this says about growing-depth gcd cuts

**PROVED.** Take any odd divisor $m$ of the whole row-$d$ cut of a nonnegative integer tape. If gaps above $B$ are more than $d$ places apart and
$$
              m>B\,2^{C L_k},
$$
then the exact formula [for isolated peaks (5)](GILBREATH-NIM-ENTROPY.md) holds. At each output either the reading is zero or it equals $m$ times the integer quotient of an input peak by $m$, selected by the submask test. The gap remainders are killed modulo two by the $d$th difference. On actual primes, in the range of [the moving prime markers](GILBREATH-DEEP-MARKERS.md), this gives the single sign template with flips at odd quotients in [the phase restrictions (7)–(8)](GILBREATH-NIM-ENTROPY.md). The same substitution with $s$ marks applies to near-equal overlapping peaks. For example at $d\le(\log N)^{1/\alpha}$ the single-peak factor $2^{C L_k}$ is $N^{o(1)}$.

**OPEN.** No lower bound matching the entropy exponent is claimed. A single narrow direction can use a large part of the gasket with very few switches. Conversely many independent hot sources evade the sparse encoding. In particular a general $\{0,3\}$ strip at large depth need not have a sparse initial row or a contrast growing with $d$. The result controls propagation of near-extreme values, and gives no universal loss on actual prime winners.

### Finite size and the number 182

Let $J_k$ be the largest strictly increasing chain in both $x,y$ in $[0,2^k)^2$ with $x\mathbin{\&}y=0$. **FINITE-EXACT** for $k=1,\ldots,14$,
$$
   J_k=1,2,3,6,10,19,32,59,101,182,315,558,970,1700.
$$
Sort by increasing $x$ and within each $x$ by decreasing $y$. An increasing subsequence of $y$ then uses at most one point at each $x$. Maintain the smallest terminal value of each achieved subsequence length by replacing the first tail at least as large as the next value, or appending if none exists. All $3^k$ points are visited. The number 182 here is a **chain length** at $k=10$. Its occurrence as a [diameter for 39 offsets](GILBREATH-39-182.md) supplies no map between the two extremal problems.

Run `python3 -B gilbreath_switch_chains.py` here. The [checker](gilbreath_switch_chains.py) also uses a separate grid recurrence through $k=10$ and checks the order and two-projection reconstruction on 61,440 short path, offset and subsequence cases.
