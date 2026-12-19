# A Sierpiński projection forces disjoint switches with distinct residues

**PROVED using the two inherited prime-sign estimates below.** The simultaneous separation and distinct-residue conclusion of [disjoint cuts](GILBREATH-CUT-PACKING.md) holds unconditionally at some dyadic width in **every fixed power band**. The conclusion in that note about a positive proportion of the widths still uses attainment of the spectral edge. The new argument for the other case produces a whole grid of occupied boxes at a selected width. It uses no lower bound on matrix rank in that case.

Number odd primes from $p_0=3$, put $f_i=(p_i-1)/2\bmod2$, $g_i=(p_{i+1}-p_i)/2$ and $A(t,i)=(D^tg)_i$ with $D$ adjacent absolute difference. A switch at $(d,i)$ means the two entries there and at $i+1$ have opposite parity. Its output at $(d+1,i)$ is odd. Write $W_t=A(t,0)$.

For **every** $n\ge1$ take the last $s<n$ with $W_s$ odd, put $u=n-s$ and take the cone ending at $X=A(s,u)$. Fix
$$
                      0<\alpha<a<b<1,\qquad K\ge1
$$
with $K$ integral. For all sufficiently large $n$ there is a power of two $B\in[n^a,n^b]$ such that **for every** $0\le d\le n^\alpha$ the cone contains $K$ switches at depth $d$ with

* pairwise column distances at least $B$,
* pairwise distinct columns modulo $B$.

Thus their supporting gap intervals are disjoint. In the case $\beta>1/2$ below one can take their circular residue distances at least $B/(4K)$, using the same $K$ disjoint top intervals at every depth. No assumption on earlier safety, terminal parity or the direction of a winning branch is needed.

## A missing column leaves one possible background

Write $\Delta=1+S$ over $\mathbb F_2$ for forward differencing and $P_j(x)=\binom{x}{j}\bmod 2$ on all integers, using the periodic extension. Let $F$ be any binary Newton polynomial of degree at most $m$ in these functions. Observe it on $u,\ldots,u+m$ and let $J$ be the positions of its ones relative to $u$. Write
$$
               m=vH+w,\qquad 0\le w<H,\qquad H=2^l .
$$
There is a **single** Newton polynomial $G$ of degree at most $w$ such that, for every integer $q$ and $0\le r<H$,
$$
                 r\notin J\bmod H
       \quad\Longrightarrow\quad F(u+qH+r)=P_v(q)G(r).             \tag{1}
$$
Indeed translate the origin to $u$. Lucas splits order $kH+j$, $0\le j<H$, into $P_k(q)P_j(r)$. At $k=v$ only $j\le w$ occur, giving $G$. Off the marked columns, the first $v$ samples $q=0,\ldots,v-1$ vanish. Triangular inversion kills each lower coefficient. This includes $v=0$. For $r\le w$ we have one more sample, so even $G(r)$ vanishes there.

This sharpens the two shared factors in [the truncated Pascal calculation](GILBREATH-ODD-SUPPORT.md#a-truncated-pascal-column-is-a-product) to one outside the occupied residues. Three cases illustrate what this buys.

1. A **set bit** $H$ of $m$ makes $v$ odd. On every even block $q$, the right side is identically zero. In fact all readings in that block are determined column by column by the observed even blocks. On $q=2z$, only the even orders $k<v$ survive, and the first $(v+1)/2$ even blocks are observed in full. An odd read therefore needs a source even in the **same residue modulo $2H$**.
2. A **gap in the bits** leaving $w$ small makes the right side periodic within each block, with period the first power of two strictly above $w$. The scalar may depend on the block.
3. One cannot delete $G$ in general. For $m=2H$, $F(u+x)=P_{2H}(x)$ only the last sample is marked. At $q=2$ every unmarked column reads one. This is the first positive even quotient, already sharp at $H=2$.

The Sierpiński mechanism here is the separation of the low digits and the last possible high digit of the **degree**. A covering of column residues must retain the terminal partial block. Just counting all the ones in a Pascal row loses this information.

## Why the prime tape fills the grid

Use $d_*=\lfloor n^\alpha\rfloor$, $r_*=d_*+2$. We have $s=n^{1-o(1)}$ by [the prefix period argument](GILBREATH-CUT-PACKING.md#where-the-prime-input-is-used). Put
$$
 F(i)=\Delta^{d_*+1}\sum_{t=0}^{s}(W_t\bmod2)P_t(i),\qquad m=s-d_*-1 .
$$
On $0\le i\le n-d_*-2$ this is $\Delta^{r_*} f_i$, since the wall coefficients between $s$ and $n$ vanish in parity. On $u,\ldots,u+m$ its marked samples are exactly the switches in the cone at $d_*$, with at most **one** toggle at $u+m$. This is the [last-sample convention](GILBREATH-ODD-SUPPORT.md). We allow this extra residue throughout.

Let $\beta$ be the supremum of real parts of nontrivial zeros of $L(z,\chi_4)$. For an attained supremum use the [separated-row theorem](GILBREATH-RANK-BANDS.md) and [block-to-residue matching](GILBREATH-CUT-PACKING.md#a-matching-of-physical-blocks-to-residues), exactly with the fixed band and $K$ here. This gives the first conclusion. It includes $\beta=1/2$.

For $\beta>1/2$, fix $0<\tau<1/d(\beta)-1$ with $d(\cdot)$ the density exponent of [the short-window sign theorem](GILBREATH-LOG-MISMATCH.md#the-stronger-local-statement-off-the-critical-line), allowing any fixed $\tau>0$ if $d(\beta)=0$. We use the following consequence for any fixed $\eta>0$. In ranks $[H,6H]$, no interval of length at least
$$
                  C H/(\log H)^\tau                              \tag{2}
$$
admits a prime-sign period $\le H^{1-\eta}$ for all large $H$ and a suitable fixed $C$. Indeed center a prime-value window at the middle prime of the proposed interval, which has size $\asymp H\log H$. With exponent $1+\tau$ the window in the linked result contains $O(H/(\log H)^\tau)$ ranks by the same short-interval prime count used there. Choose $C$ large enough and reduce the period-saving exponent slightly. The inherited theorem excludes even an exact fit on that contained window.

Choose two constants $a<a'<b'<b$.

* If $m$ has a set bit $H$ in $[n^{a'},n^{b'}]$, choose it and take one entire even $q$ block in $[H,6H]$ in the translated coordinates of (1). The unmarked columns have background zero.
* Otherwise take a dyadic $H\asymp n^{(a'+b')/2}$. Then $w<2n^{a'}$. Use any full block there. The background in (1) has a dyadic period $P\le 4n^{a'}$. Take $P=1$ in the set-bit case.

In either case **every interval** of at least $2C H/(\log H)^\tau$ consecutive residues in $[0,H)$ contains a mark from $J\bmod H$. Otherwise $F$ would agree with this periodic background on the corresponding interval. Thus $\Delta^{P+r_*} f=0$ wherever supported there. Raise the order to the next dyadic $Q\ge P+r_*$. This gives $f_i=f_{i+Q}$ throughout the interval wherever the two endpoints fit, by $\Delta^Q=1+S^Q$. Here $Q\le H^{1-\eta}$ for some fixed $\eta>0$. All ranks used are below $n-d_*-1$. This contradicts (2). Deleting the possible extra mark at most doubles the maximum length of a hole, up to one site.

## Keeping the row address as well as the residue

Choose a power of two $R\asymp(\log H)^{\tau/3}$, and put $B=H/R$. Then $B\in[n^a,n^b]$. Divide $[0,H)$ into $R$ consecutive rows of length $B$, and each row into $R$ equal intervals. **Every one of these $R^2$ boxes** contains a true switch projected modulo $H$ because $H/R^2\gg H/(\log H)^\tau$ with ratio tending to infinity. This also works for any fixed exponent smaller than $\tau/2$ in place of $\tau/3$.

Pick $K$ rows separated cyclically by at least two row steps. In them select occupied boxes near the $K$ equally spaced circular addresses modulo $B$, one per row. The actual columns differ by at least $B$ even if their representatives come from different periods of $H$. For slack take at least three row steps and residue distances $\ge B/(2K)$, possible for large $R$. For each selected odd output, every earlier cut through its triangle has an odd entry by XOR closure. At row $d+1$ this gives a switch at $d$ within $d_*$ sites of the original column. Since $d_*=o(B)$, the claimed margins and common top intervals follow. The same construction with every third row and every third box gives $\gg R$ simultaneous switches with circular residue distances $\gg B/R$.

## Consequence for a surviving three

At an even first failure of height $h$, the last-one identity gives $X=h+1$. Suppose its winner pays nothing after date $k\le n^\alpha$ through row $s$. By [the route gcd identity](GILBREATH-ROUTE-GCD.md) all readings on its row-$k$ support are multiples of $X$. For $k\le d\le n^\alpha$ the separated outputs just proved are **odd multiples of $X$**, with distinct residues modulo the same $B$. In particular $h=2$ forces these copies on the strip leading to three. No upper cap is imposed.

If $k\ge1$ and its payment is coprime to $X$, the row immediately before $k$ has constant nonzero residue modulo $X$ throughout that support. Thus the separated switches at $k-1$ all pay positively and their top winners are distinct. Exactly the same column argument applies to the last odd stage of a [positive chain](GILBREATH-TRANSLATED-STAGE.md) starting at $T\le n^\alpha$ on the anchored cone. Use the gap polynomial there of degree at most $E$, take $F=\Delta^{T+1}$ of it, $m=E-T-1$, and use the stage's left column in place of $u$. The whole stage is positive and every switch there costs a positive payment. There is no last-sample toggle in that application. In the attained case the matching argument applies to this polynomial as well, since the only ingredients are its observed $m+1$ consecutive samples and $\Delta^{T+2}f$ on the prime prefix.

**OPEN.** These witnesses cannot all be charged to one winner merely because they lie in its support. A binary grid can meet every box while having rank one, for example the all-ones grid. The [two-mask estimate](GILBREATH-TWO-MASKS.md) instead restricts the dates on one path, under a separate duration hypothesis.

[Exact finite checks](gilbreath_switch_mesh.py) exercise (1), its even-block lift, the necessity of the background and the support extraction on consecutive primes. Run `python3 -B gilbreath_switch_mesh.py` here.

**FINITE-EXACT.** For $0\le m\le10$ and $H=1,2,4,8,16$, all 20,470 sample-word and width pairs give 169,894 unmarked reads and 116,136 even lifts over the signed quotient ranges in the checker. At $n=4096$, $s=4093$, $d_*=31$ and $H=2048$, all 64 boxes of the $8\times 8$ grid contain a switch. Four selected witnesses propagate to columns $23,592,1172,1748$ on row zero at width $B=256$. This finite illustration uses exact absolute differences.
