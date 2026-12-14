# A long maximum restricts the next winner, yet a wheel can hide the breaks

**PROVED for integer tapes.** Two consequences of the [maximum cut decomposition](GILBREATH-MAXIMUM-CUTS.md) go in different directions.

* After a maximum $h$ lasts $\tau$ rows and drops to $h/2<k<h$, a winner of height $k$ born from $h$ can use at most two initial marks during its first $\tau$ unpaid steps. It makes at most $\tfrac12(\log_2\tau)^2+O(\log(2\tau))$ turns there. The leading constant is sharp at every $h\to h-1$ with $h\ge3$, including the drop to a raw six. If the old maximum survived for its entire available strip length, the bound improves to $O(\log(2\tau))$.
* There exist positive half-gap models of length $N$ with a growing wheel, the prime-scale total mass, **linearly many mismatches at every shift up to $N/2$**, and gcd one in all sufficiently wide cuts through depth $\asymp N^{19/40}$. The final apex is still $\asymp N^{21/40}$. The weighted strip maximum is $N^{29/50+o(1)}$. Even a straight route can sample very few of those mismatches.

**OPEN on consecutive primes.** The second construction avoids small prime divisors after translation. It does not produce consecutive primes or impose the full collection of prime statistics. In particular its ordinary gaps have very little variation. The first result concerns only transitions at the actual maximum and winners descended from that maximum.

## Terminal blocks and the next strip

Write $D v_i=|v_{i+1}-v_i|$. On a finite nonnegative integer tape suppose the global maximum is $h$ from rows $s$ to $r=s+\tau-1$, and drops to $k$ at $r+1$. A marked strip at a maximum $h$ is a consecutive word in $\{0,h\}$ containing at least one $h$. Let $L_h$ be its greatest possible length on row $s$.

**PROVED.** On row $r$ consecutive runs of $h$ are separated by at least $\tau$ sites. Each run has length at most $L_h-\tau+1$. Consequently across the entire next row there are at most
$$
 2\left\lceil\frac{N-r}{\tau+1}\right\rceil
$$
positive cells with winning parent $h$, for a tape of length $N$.

Indeed every row-$r$ maximum requires a width-$\tau$ marked strip on row $s$ by the [maximum survival rule](../../../research/gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md). Two maxima at distance $\le\tau$ therefore have touching or overlapping strips. The entire intervening interval on row $r$ is binary scaled by $h$. No $0,h$ or $h,0$ adjacency survives on this last row of the plateau, since it would give another $h$. Hence the interval is solid $h$. The union of the cuts for a solid run has length $\tau-1$ plus the run length. Only the two ends of a run can have positive children.

Now take $h/2<k<h$. Call a marked strip on row $r+1$ **linked** if its parent interval contains an $h$. Every parent entry is congruent to $h$ modulo $k$, so the parent alphabet is exactly $\{h-k,h\}$. The $k$ marks occur at changes between the two letters. Among any three successive changes, one of the two spacings crosses an entire intervening run of $h-k$, of length at least $\tau$. Thus:

1. Every window of $\tau+1$ or fewer sites in a linked strip contains at most two $k$ marks.
2. On $\tau$ or fewer sites a pair of marks must flank one solid $h$ run, hence their distance is at most $L_h-\tau+1$.

This is local to the transition. A strip elsewhere may have a parent alphabet $\{a,a+k\}$ with $a<h-k$. Also, at $h\ge2k$ more than two parent levels are possible. Such large drops number at most $\log_2 G$ while maxima stay positive, where $G$ is the initial maximum.

## Directions from two marks

For $0\le d\le\tau$ take a height-$k$ survivor at row $r+1+d$ whose winner at row $r$ has height $h$. The whole width-$(d+1)$ cut at $r+1$ is linked, so it has one or two marks. Its normalized evolution is $\Delta=1+S$ over $\mathbb F_2$, where $S$ shifts by one. Backtrack the unique winner from the apex, writing 0 for the left parent and 1 for the right parent. A turn means a change of direction. In the [odd-turn charge](GILBREATH-TURN-RANK.md) these internal turns are unpaid when $k$ is odd.

**PROVED.** For any binary cut with one or two marks and odd apex the number of constant runs in the $d$ directions is at most
$$
 \sum_{j:\,2^j\,\text{set in }d}(j+1).
 \tag{1}
$$
For one mark the bound is $\operatorname{popcount}(d)$. For two marks at dyadic distance $b$ it is $\operatorname{popcount}(d+b)$. In particular if $L_h=\tau$, use $b=1$ for $d<\tau$. For $d=\tau$ the last backward step down to a shorter forward segment costs at most one additional run.

To see the single-mark rule, let the initial offset be $u$. An odd apex requires $u$ to be a submask of $d$, since $\Delta^d$ factors into shifts $1+S^{2^j}$ over the set bits. For the least set bit $q=2^j$, project first to time $d-q$. In the current window of $q+1$ sites only one endpoint is marked, according as the $q$ bit of $u$ is absent or present. The next $q$ backward steps all take that endpoint's direction. Repeating uses one constant piece per set bit. For dyadic $b$, a pair at positions $a,a+b$ is $\Delta^b$ of a single mark at $a+b$ on a cut extended by $b$ sites. The observed path is a prefix of the longer one.

With two marks, likewise process chunks $q$ in increasing order. Each time the projection depth still left after that chunk is a multiple of $2q$. In the window of $q+1$ sites each original mark has at most one copy, as all its shifts are multiples of $2q$. Exactly one endpoint is marked. After the first backward choice the retained window of $q$ sites has odd weight, since all binomial coefficients at depth $q-1$ are odd. It must have weight one. The remaining $q-1$ steps use at most $j$ runs by the single-mark rule. This proves (1). It also gives a simple count of possible direction words at fixed $d$. With $p=2^{\operatorname{popcount}(d)}$ contributing positions there are only $p(1+d+1-p)$ possible starting cuts, since exactly one mark contributes.

### Two consecutive heights anywhere in a dyadic cut

**PROVED.** Mark two different sites in a cut of length $2^n$, $n\ge1$. Give them consecutive nonnegative integer heights in either order. All other sites are zero. The absolute-difference apex is **exactly one**, at any separation. A marked zero is allowed. By homogeneity, heights $jm,(j+1)m$ give apex $m$.

Induct from length two. Write the new length as $2D$, the sites as $u<v$, their values as $a,b$, and $w=v-u$. In the row of width $D+1$ at depth $D-1$, each window of width $D$ has value 0 if empty, the height of its sole mark if it contains one, and 1 if it contains both. This follows from the odd binomial coefficients for a single mark and induction for the pair.

When $w>D$ the next row of width $D$ has two marked sites $u,v-D$ of heights $a,b$. When $w=D$ they coincide and the sole mark is $|a-b|=1$. When $w<D$, temporarily pad the original word on both sides with zeros. The window values from left to right are
$$
 0,\quad a,\quad 1,\quad b,\quad 0
$$
in successive constant stretches, allowing equal adjacent values. Thus on the next row the four possible marks, in order, are
$$
 \begin{array}{c|cccc}
 \text{site}&u-D&v-D&u&v\\\hline
 \text{height}&a&|a-1|&|b-1|&b .
 \end{array}
$$
Consecutive heights on this list differ by one, since $x\mapsto|x-1|$ preserves adjacency on nonnegative integers. The actual width-$D$ row keeps exactly two consecutive marks from this list. Indeed $[0,D-1]$ contains one representative of each of $u,v$ modulo $D$, and these residues are distinct. Applying induction once more on this row, or using single-mark survival for $w=D$, proves the assertion.

### Sharpness, including the transition from eight to six

**PROVED.** Put $n\ge3$, $d=2^n-2$, $x_1=0$ and
$$
 x_{j+1}=x_j+y_j,\qquad y_j=\frac{2^{j+1}+(-1)^j}{3}\quad(1\le j<n).
$$
The pair $a=x_{n-1}, b=x_n$ on $d+1$ sites gives exactly
$$
 2+\sum_{j=2}^{n-1}2\lfloor j/2\rfloor=\tfrac12 n^2+O(n)
$$
turns. For the chunk $q=2^j$, the left address is $x_j$. The relation $x_{j+2}-x_j=2q$ gives the two projected offsets $0,y_j$ modulo $2q$. Both actually occur, since all multiples of $2q$ from 0 to $2^n-2q$ occur as shifts. The first choice is right, then the single mark has offset $y_j-1$. Its directions are the bits of $y_j-1$ read low to high, each repeated for its bit weight. The chunk advances $y_j$ as asserted. The first chunk reads 10. For $j\ge2$ the padded $j$-bit word of $y_j-1$ from high to low is $10$ repeated $\lfloor j/2\rfloor$ times, followed by a zero for odd $j$. Counting changes including the initial right step and the one change between the first and second chunks gives the formula.

This pair occurs after a genuine maximum drop. Set $\tau=2^n$ and take $2\tau-1$ sites, with $h\ge3$ at $\tau-1$, $h-1$ at $a$ and $\tau+b$, and zero elsewhere. Every width-$\tau$ window contains the central mark and at most one other mark. By the two-height theorem, row $\tau-1$ is $1^{a+1},h^{b-a},1^{d+1-b}$, using superscripts for repetition. The next row has just two $h-1$ marks at $a,b$. Adding one to the entire top tape gives positive entries and identical rows from depth one onward. The shortened height-$h$ plateau still has duration at least $d$. At $h=4$ every turn counted above is an unpaid odd turn.

## A growing wheel with dense mismatches and a large final apex

**PROVED by construction.** There are arbitrarily large $N$ and positive integer tapes $g$ with the following simultaneous properties. Write $T=2^{19u}$, $B=2^{21u}$, $N=BT+5$ for integers $u\to\infty$ and $K$ for an absolute constant.

* $\sum_i g_i\sim N\log N/2$, $\max g_i\sim3B$, and the cumulative offsets of $2g$ omit a residue modulo each prime through $\sqrt{\log\log N}$.
* For every shift $P>0$, every interval of $\ge KT\log N$ valid starting sites has a positive absolute proportion of parity disagreements between $g_i,g_{i+P}$. For $T\nmid P$ only $K\log N$ starting sites are needed. In particular all $1\le P\le N/2$ have $\gg N$ mismatches.
* At every depth $0\le d<T/2$ every consecutive row interval of length $\ge T/2+K\log N$ has gcd one. More precisely, on a top block of width at least $Q+K\log N$ this holds for its depth-$d$ cut, with $Q$ the least power of two strictly greater than $d$.
* The left wall at all positive depths $1,\ldots,N-2$ is binary, yet the apex at $N-1$ is $\asymp B$. From row one on the only hot site is the right endpoint. After the first $T$ steps its winner pays only at times separated by multiples of $T$. Every attained maximum has $L_h=\tau_h$ and
$$
 \max_h h^{1/5}L_h=N^{29/50+o(1)} .
$$

The wheel is a translation condition on the offsets. The original depth-zero entry $g_0$ is large. A separate version with $g_0=1$ is given below. Compare the [deep markers](GILBREATH-DEEP-MARKERS.md) on actual primes. Even demanding all the indicated local gcd tests to polynomial depth and very many raw mismatches leaves a further dynamical step.

### The two time scales

Construct the reversed tape $(E,u_0,\ldots,u_{N-2})$. Take $W$ odd, $W\sim\log N$, divisible by every odd prime through $\sqrt{\log\log N}$. The product of these primes is at most $\exp(O(\sqrt{\log\log N}\log\log\log N))=o(\log N)$, so an odd multiple of the required size exists. Set $E=W\lceil 3B/W\rceil$.

Let $D_0=T/8$. Use binary words $C_0,\ldots,C_B$ and $F_0,\ldots,F_{D_0-1}$ with $C_0=F_0=0$. Define
$$
 c_i=C_{\lfloor i/T\rfloor}\oplus F_{\lfloor i/8\rfloor\bmod D_0}.
$$
We construct $u$ with
$$
 u_i\bmod2=\left((W+1)/2+i\right)\bmod2\ \oplus c_i,
 \qquad z_i=|u_{i+1}-u_i|=1\oplus c_i\oplus c_{i+1}.
 \tag{2}
$$
In signed coordinates $v_i=2u_i-W$, begin alternating $1,-1$. At every phase change at $l$ (so $8\mid l$ and $c_l\ne c_{l-1}$), write at $l-2,\ldots,l+3$ the pattern
$$
 \varepsilon(1,3,3,5,3,1),\qquad \varepsilon=(-1)^{c_{l-1}}.
$$
Resume alternating from $-\varepsilon$. The changes are at least eight apart and the last possible change at $BT$ fits. The sole zero difference per change is at $l-1$. This proves (2) by parity along the tape. All $u_i=(W+O(1))/2$, giving the mass bound.

The signs of successive patterns alternate. Between them come whole pairs of opposite signs. The partial sums modulo $W$ of $2g$ in reverse order, including the spike $2E$, therefore lie in
$$
 \{0,1,4,7,9,12,15,16\}.
$$
These are the partial sums through a positive and then a negative pattern, and include both intervening alternating phases. They miss a class modulo each of $3,5,7$ and automatically at larger primes dividing $W$. Reversal translates and negates the residues. At 2 all offsets are even.

### What the winner pays

Row one in reverse order is $(E-u_0,z)$. All siblings are binary. At step $t$ from row $t$ to $t+1$, $1\le t\le N-2$, the endpoint sees $m_t=(\Delta^{t-1}z)_0$. Since $z$ is binary, this is its exact integer reading. Its part from $F$ and the constant in (2) is $T$-periodic and vanishes after $T$ differences. The remaining input has marks only at $jT-1$, with value $C_j\oplus C_{j-1}$. The binary submask rule gives for $t>T$
$$
 m_t=0\quad(T\nmid t),\qquad
 m_{\ell T}=\bigoplus_{j-1\subseteq\ell-1}(C_j\oplus C_{j-1}),\quad 2\le\ell\le B.
 \tag{3}
$$
Here $\subseteq$ means bitwise submask. Thus at most $T+B$ units are paid and the endpoint stays $\asymp B$. Every other entry from row one onward is binary. At the first row of any such maximum its marked strip extends through the initial zeros of the binary tail. The first one at tail index $a$ reaches the sibling exactly $a$ rows later, since the triangular XOR has diagonal one. If the entire tail is zero the maximum survives to the apex. Hence $L_h=\tau_h$ in both cases. At depth zero the spike is isolated and drops immediately, so equality holds there too.

Choose the unconstrained $C,F$ bits independently and uniformly. The whole transform in (3), including its formal coordinate at $\ell=1$, is triangular with diagonal one. Thus the actual bits at $\ell=2,\ldots,B$ are independent fair bits. With probability tending to one no zero run there exceeds $4\log_2 B$, by a union bound. Therefore
$$
 c B^{1/5}T\le \max_h h^{1/5}L_h\le C' B^{1/5}T\log B
$$
for absolute $c,C'>0$. For the lower bound there are always $T$ rows between successive allowed payment times after the transient. This attains the exponent in the [first-row obstruction](GILBREATH-MAXIMUM-CUTS.md). There are no turns anywhere on the endpoint route.

### Why the shifts still disagree

On a word of independent fair bits with the first fixed to zero, differences between pairs a fixed positive distance apart are independent fair bits. The edges form disjoint paths, whose differences can be prescribed arbitrarily once each path's first bit is set. For $m$ such differences, the probability either answer occurs fewer than $m/4$ times is at most $2(2/3^{3/4})^m$, by applying Markov to $3^{-X}$ for the count $X$ of either answer. Thus, simultaneously for $C$ and $F$, every fixed positive lag on every interval of at least $K_0\log N$ valid indices has both answers at least a quarter of the time, with probability tending to one. There are $O(N^3)$ choices, and $K_0$ can be any sufficiently large absolute constant.

Inside the bulk $u$, if $P$ is a multiple of $T$, compare whole $T$-blocks. The difference is exactly a fixed positive lag of $C$. An interval of $KT\log N$ sites contains sufficiently many whole blocks. If $T\nmid P$, choose a residue $s\bmod8$ such that $\lfloor(P+s)/8\rfloor$ is nonzero modulo $D_0$. There is such a choice since either $8\mid P$ or two consecutive quotients are available. On sites $i\equiv s\bmod8$ the two $F$ indices thus differ modulo $D_0$. Split an interval of $\lceil K\log N\rceil$ sites wherever $i$ or $i+P$ crosses a $T$-boundary. There are at most three pieces. On the longest piece the $C$ contributions are fixed, and the selected sites give consecutive $F$ indices paired at a fixed nonzero ordinary lag, possibly in reversed order. Taking $K$ large compared with $K_0$ gives a fixed positive fraction of disagreements. Tile a longer interval by test intervals, losing at most a constant factor. Excluding the single endpoint pair involving $E$ and reversing the order can be absorbed in $K$.

For the gcd statement, at $d=0$ adjacent bulk values differ by one except at isolated sites. At $1\le d<T/2$, if a cut lacked a bulk one, the bulk part would vanish. In particular $\Delta^d$ would vanish modulo two on the bulk, and $\Delta^Q=1+S^Q$ would vanish on its remaining valid sites. This contradicts the mismatch bound for shift $Q<T$, enlarging $K$ to allow for the endpoint. This proves all simultaneous assertions by positive probability for sufficiently large $u$.

**Anchored variant.** If wheel and mass conditions are dropped, set each $u_i$ to the unique member of $\{1,2\}$ with its previous parity, complementing all those parities first if needed so the leftmost gap is 1. Keep $E$ unchanged. This preserves $z$, all bulk mismatches, and the gcd argument. The depth-zero wall is now binary too. Neither variant is a counterexample for primes.

## Reproduction

**FINITE-EXACT.** Run `python3 -B gilbreath_dynamic_breaks.py` in this directory. The [checker](gilbreath_dynamic_breaks.py) tests all words on $0,1,2,3$ of lengths 2 through 8, finding 188,733 drops and 55,284 linked strips at $h<2k$. It checks (1) on all 16,578 odd-apex one- or two-mark cuts at depths 1 through 64. It also tests the consecutive-height theorem on the 4,557 two-site choices at lengths $2,4,8,16,32$ with left height $1$ through $7$ and right height one less. It constructs the sharp examples for $h=3,4,7$ and $3\le n\le9$, giving $4,6,10,14,20,26,34$ turns. A separate finite model at $W=105,T=64,B=128$ gives width 8,197, apex 306, longest plateau 448, and a minimum of 892 bulk mismatches over shifts 1 through 4,098. The asymptotic existence argument does not use these counts.
