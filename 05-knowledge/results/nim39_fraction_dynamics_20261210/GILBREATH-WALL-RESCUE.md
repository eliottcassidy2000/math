# A wall failure needs a pair or a straight run

**PROVED for every nonnegative integer tape.** A first Gilbreath failure either comes straight from the newest half-gap or requires **two adjacent large cells**. Their time and height satisfy a joint constraint. At a late last turn the pair can sit close to the wall. An early last turn leaves a long straight section where binary rank forces actual loss. For arbitrary paths the same proof gives a weighted bound with an extra term for unpaid turns.

The arithmetic needed to exclude all such pairs for primes is **OPEN**. The [sixes and the two wedges](GILBREATH-SIXES.md) explain why excluding every orange cell with $x<3t$ would suffice. Here isolated orange cells can approach the wall as late as one likes.

## The exact price of a turn

Use $A(0,x)=g_x$, $A(t+1,x)=|A(t,x+1)-A(t,x)|$, $W_t=A(t,0)$. For primes $p_0=3,p_1=5,\ldots$ take $g_i=(p_{i+1}-p_i)/2$. The original left edge of ones continues exactly while $W_t\in\{0,1\}$, since its next value is $|1-2W_t|$.

Fix $n\ge1$. On the previous diagonal put
$$
 b_j=A(n-1-j,j),\quad S_m=\sum_{0\le j<m}b_j,\quad
 P_m=\sum_{0\le j<m}(b_j\bmod 2),\qquad 0\le m\le n.
$$
For $1\le x<n$, let $t=n-1-x$ and write $L,M,R$ for $A(t,x-1), A(t,x), A(t,x+1)$. Put
$$
 D_x=M-R-|M-L|=\min(L,2M-L)-R .
$$
Then
$$
 \boxed{W_n=\max\left\{W_{n-1}-A(n-1,1),\quad
 g_n-S_n,\quad \max_{1\le x<n}(D_x-S_{x-1})\right\}.} \tag{1}
$$
Omit the empty maximum. Each term follows a path, retaining a parent and subtracting its sibling. Following prescribed steps gives a lower bound by $|a-b|\ge a-b$. In the other direction, follow the larger parents backwards from $W_n$, choosing either parent at a tie. Every step gives equality. Going forward, a step stays at the same column or moves one to the left. An entirely leftward path pays $S_n$. A final stay at the wall gives the first term. Otherwise its last stay is at $(t,x)$, paying $R$. The next left move pays $|M-L|=b_{x-1}$. The remaining $x-1$ moves pay $b_{x-2},\ldots,b_0$. This proves (1).

In the [dominant driver criterion](../../../research/weil_gilbreath_top_safe_interval_and_last_dominant_driver_20261214.md) dominance of the old cell $M$ is $M>1+S_x$. Its actual contribution in (1) is $M-S_x-R$. The right neighbor matters. In tournament language the row vertices are positions, the comparison is height, oriented from larger to smaller, and equal heights form a tied class. That transitive comparison locates the winner. Computing (1) still needs the positions and the losing heights.

At a first failure $W_n=h\ge2$, the wall term is impossible. Either
$$
 g_n=h+S_n,\qquad\text{or}\qquad
 D_x=h+S_{x-1},\quad
 \min(L,M)\ge h+S_{x-1}+R. \tag{2}
$$
The second case forces $x\ge2$ since $x=1$ would give $L=W_t$. In fact
$$
 L\le \sum_{i=0}^{x-1}\binom{x-1}{i}W_{t+i}\le2^{x-1}
$$
by iterating $A(t,y+1)\le A(t,y)+A(t+1,y)$. So $x\ge 1+\lceil\log_2 h\rceil$.

**The first possible turn next to the wall is rigid.** At $x=2$, $L\le2$ forces $L=h=2$, $R=W_{t+2}=0$ and $W_t=W_{t+1}=1$. Hence $|M-L|=A(t+1,1)=1$ and $M\ge2$. The row must begin $(1,2,3,0)$. Conversely this prefix gives wall values $(1,1,0,2)$ from that row, with this very last stay. The positive tape $(1,2,4,1,1)$ realizes it at $t=1$. The [last preceding wall one](../../../research/gilbreath_first_even_failure_forces_rightmost_mod_three_strip_20261214.md) gives another restriction when $g_0=1$. If it is at $s<n$, row $s$ starts with $n-s$ ones and then $h+1$, since successive zero differences extend the constant prefix. Thus the final $n-s$ moves are left and $x\ge n-s$.

## How little must be excluded

**PROVED sufficient test.** Start with $g_0=1$. For every $n\ge1$, it suffices that
$$
 g_n\le1+S_n,\qquad
 \min(L,M)-R\le1+P_{x-1}\quad(2\le x<n). \tag{3}
$$
Indeed $D_x\le\min(L,M)-R$ and $P_m\le S_m$. Even the parity part of this test can be read from the binary wall already seen, by horizontal shift $I+\Delta$ in characteristic two,
$$
 b_j\bmod2=\bigoplus_{k=0}^j \left(\binom jk\bmod 2\right)(W_{n-1-k}\bmod 2).
$$
Test (3) can reject safe prefixes. On $(1,2,4,4,1)$, $n=4$, $x=3$, the left side of the pair test is 3 and the right side is 2. The wall is $(1,1,1,1,0)$. Using $D_x$ in place of $\min(L,M)-R$ or restoring any of the discarded even costs gives valid relaxations.

A **strict weakening** of the orange wedge on general tapes uses (3) only for pairs with $x-1<3t$, and $D_x\le1+S_{x-1}$ elsewhere, keeping the top condition. The wedge implies these conditions by $L\le1$ inside and (1) outside. Their sufficiency follows from (2). For strictness let $s\ge2$ and take
$$
 g=(1,\underbrace{2,\ldots,2}_{s},4,3,3,\ldots).
$$
At each depth $1\le d\le s$, the row starts with a one, then zeros up to a single 2 at $x=s+1-d$, then a one and a binary tail. Direct differencing proves this inductively, and depth $s+1$ is binary. No pair of orange cells occurs after depth zero. Row zero satisfies the pair test since every downward jump is at most one. The top condition follows from the previous gap alone except at the 4, where $S_{s+1}\ge g_s+W_s=3$. This infinite family passes even (3) and has an orange at $(s,1)$.

## A rank bound after deleting any initial time interval

Use the binary prime labels $f_i=(p_i-1)/2\bmod2$, or any labels with $f_i\oplus f_{i+1}=g_i\bmod2$. Set $B_j(z)=[u^j]\,(1+u)^z\bmod2$ for every integer $z$.

**PROVED.** Suppose on a rectangle of indices $i=i_0+Bu+v$ with $B$ dyadic, $0\le u<A$, $0\le v<B$, the labels are a sum modulo two of terms $a_j B_j(c_j\pm i)$ with arbitrary signs and integer shifts. Write $\mathcal R$ for the binary rank after XOR of consecutive rows. For any $d\ge0$,
$$
 \mathcal R\ \le\ \lfloor d/B\rfloor+
 2\sum_{j>d}a_j . \tag{4}
$$
The factor two becomes one if for each high term the quotient $\lfloor(c_j\pm i)/B\rfloor$ at fixed $u$ is independent of $v$.

Indeed, for $j=B\ell+r$, the bit factors as $B_\ell(C_v\pm u)B_r(w_v)$ by $(1+z)^B=1+z^B$, writing $c_j\pm(i_0+v)=BC_v+w_v$, $0\le w_v<B$. This works for negative arguments as a formal series. The column-dependent quotient has at most two values, so each atom has rank at most two. More importantly **all** terms with $j\le d$ use the same vertical span of $B_q(u)$, $0\le q\le\lfloor d/B\rfloor$. To see it, expand
$$
 (1+z)^{C_v\pm u}=(1+z)^{C_v}\sum_{q\ge0}B_q(u)((1+z)^{\pm1}-1)^q
$$
through degree $\ell$. A vertical difference kills the constant. This proves (4). With $E$ individual label edits, add $E$ to its right side by rank subadditivity before differencing.

For (2), use the previous $n$ gaps. Newton interpolation on the reversed labels gives
$$
 f_i=f_n\oplus\bigoplus_{j=0}^{n-1}(b_j\bmod2) B_{n-j}(n-i),\quad 0\le i\le n .
$$
The coefficient of order $n-j$ is the corresponding binary difference on $[j,n]$. Use any panel in $[1,n]$ and write $c=2$, or $c=1$ if its final index is congruent to $n\bmod B$. In the latter case the reversed argument runs through whole aligned blocks. Then
$$
 \boxed{P_m\ge\left\lceil
 \frac{(\mathcal R-\lfloor(n-m)/B\rfloor)_+}{c}
 \right\rceil .} \tag{5}
$$
Here $z_+=\max(z,0)$. In particular $m=x-1$ discards exactly the orders through $t+2$. No turns on that final straight stretch can substitute for loss.

Let $G=\max_{i\le n}g_i$. Since every later cell is bounded by $G$, a first failure $h$ needs
$$
 g_n\ge h+\lceil\mathcal R/c\rceil
 \quad\text{or a pair satisfying (2) with}\quad
 t\ge B(\mathcal R-c(G-h))-2,\qquad
 x\le n+1-B(\mathcal R-c(G-h)). \tag{6}
$$
One may use a smaller bound on the two local heights in place of $G$ for that pair. For $c=1$ choose the last $A=\lfloor n/B\rfloor$ whole rows ending at $n$.

**CONDITIONAL reduction.** For $B$ the least power of two at least $\sqrt n$, suppose $\mathcal R=A-o(B)$ on these aligned panels and $G=o(B)$. Then any sufficiently late first failure requires $t=n-o(n)$ and $x=o(n)$. Indeed $0\le n-AB<B$ and $B^2<4n$. It would suffice to exclude adjacent orange pairs in *any* fixed strip $x\le\delta t$ with $\delta>0$ beyond a threshold, and check the finite remainder. Even $\mathcal R\ge\rho A$ for a fixed $\rho>1/4$ would put the necessary pair inside $x<3t$ under the same gap hypothesis. These hypotheses are unproved. Equations (2) and (5) apply without them.

## All paths pay a weighted price

Use the [delayed interpolation](GILBREATH-TURN-RANK.md) for a path on $N$ consecutive gaps. On the interior labels its coefficients $a_j$ for $1\le j<N$ are the skipped parity on a straight step and the retained parity on a turn, reading the sibling at depth $j-1$. The first backward step is straight by convention. The impulse of order $N$ vanishes on this interior. All signs and shifts are allowed in (4). Taking $d=kB-1$ gives, simultaneously for $1\le k\le\mathcal R$,
$$
 \sum_{j\ge kB}a_j\ge\left\lceil\frac{\mathcal R-k+1}{2}\right\rceil,\qquad
 \sum_{j=1}^{N-1} j a_j\ge
 B\left\lfloor\frac{(\mathcal R+1)^2}{4}\right\rfloor . \tag{7}
$$
The weighted bound follows by summing the tail bounds and using $j\ge B\lfloor j/B\rfloor$. On a positive winner with sibling payment $m_j$, set $Z_j=1$ for a turn at an odd active cell skipping a zero, zero otherwise. Then $a_j\le m_j+Z_j$. Equation (7) therefore forces late payments or late unpaid odd turns. It does not justify charging a payment for each turn.

## When distinct prime mismatches force distinct losses

The [Nim mismatch argument](NIM-TURN-MISMATCH.md) counts runs of ones in a mask. A single mask can have many runs. On a straight approach to the wall one can instead use **zeros in the endpoint** to prevent reuse of the same mask.

**PROVED, deterministic.** For a given $n$, mark powers $P=2^k$, $k\ge1$, by two conditions, allowing a different integer $d\ge2$ at each mark. Put $B=2^dP$. Require
$$
 B\le n,\qquad P/2\le n\bmod B<P,\qquad
 f_i\ne f_{i+P}\quad\text{for some }P\le i<i+P\le B/2. \tag{8}
$$
For every $0\le m\le n$,
$$
 P_m\ \ge\ \#\{\text{marked }P>n-m\}. \tag{9}
$$
Each detected scale forces its own odd sibling on that part of the straight approach. A mismatch of half-gap bits suffices if its four prime endpoints lie in the indicated interval.

In fact take any expansion of the labels there into a constant and atoms $B_j(n-e_j-i)$ with $0\le e_j\le P_{\min}/8$ for the smallest marked power used. In (8) let $r=n\bmod B$. The two arguments have the same quotient on division by $B$, since $r-e_j<P$ and both ranks lie in $[P,B/2]$. Their low $k$ bits agree. A term witnessing a mismatch must therefore require some bit between $k$ and $k+d-1$, in particular $j\ge P$. But the corresponding $d$ bits of $n$ are all zero, and bit $k-1$ is one. Every smaller marked block with parameters $P',B'$ has $B'\le P/2$, because its zero bits cannot cover bit $k-1$. At every rank $i'\le B'/2$ the residue $r-e_j-i'$ lies in $[0,P)$, so the witnessing atom is zero there. One term cannot witness two marked scales. Apply this to the reversed Newton formula with $e_j=0$. Its marked orders $j>n-m$ count exactly $P_m$. This proves (9).

For any route through $g_0,\ldots,g_n$ with at most $P_{\min}/8$ right-end deletions in backward order, the same count forces distinct selected coefficients $a_j=1$ of the [delayed expansion](GILBREATH-TURN-RANK.md), each with $j\ge P_{\min}$. Indeed use the expansion without reflection, with virtual initial direction left. Its proof by triangular reads works for either first direction. The shift $e_j$ counts right-end deletions so far. An actual initial right deletion now counts as a turn. Thus these general routes pay in odd siblings or turns, with the same possible unpaid term as (7). On the straight tail in (2), (9) counts actual positive loss without a turn correction.

**CONDITIONAL logarithmic loss for almost all endpoints.** Suppose the supremum of the real parts of nontrivial zeros of $L(s,\chi_4)$ is attained. For every fixed $0<\eta<1$ there is $\kappa>0$ such that, apart from $O_\eta(N^{1-\kappa})$ integers $n\in[N,2N)$,
$$
 \min_{0\le q\le n^{1-\eta}+2} P_{n-q}\gg_\eta\log n .
$$
Here and below $q$ is an integer. In particular straight failures and last stays $t\le n^{1-\eta}$ at these endpoints must pay this many odd siblings. The same scale count holds for the delayed reads of every route with at most $n^{1-\eta}$ right-end deletions.

By the [attained-edge sign theorem](../../../research/gilbreath_off_anchor_logarithmic_mismatch_floor_attained_edge_20261214.md), some fixed $d$ ensures the last condition in (8) for every sufficiently large dyadic $P$. Indeed take physical prime cutoff $X=K P\log P$ with fixed $K$ large enough that $P\le cX/\log X$. Prime counting puts the ranks for $[X,CX]$ between $P$ and $2^{d-1}P$ for $d$ large enough. Without a mismatch the sign word there would be $P$-periodic.

Set $L=\lfloor\log_2 N\rfloor$. Among the low $L$ independent binary digits on a complete residue system modulo $2^L$, take disjoint blocks of $d+1$ digits starting at positions $k-1$ with $(1-\eta/2)L\le k\le(1-\eta/4)L$. There are $\gg_\eta L$ trials. Each has probability $2^{-d-1}$ of the required one followed by $d$ zeros in increasing order of significance. The number $Y$ of hits among $J$ trials satisfies $\mathbb E[2^{-Y}]=(1-2^{-d-2})^J$. Thus fewer than a small constant times $J$ hits have probability $\exp(-\Omega_d(J))$. Each residue occurs at most twice in $[N,2N)$. These powers exceed $8(n^{1-\eta}+2)$ eventually, proving the claim.

**PROVED without the spectral hypothesis on a thinner set.** For every fixed $\eta,\epsilon\in(0,1)$ and integer $K\ge1$, at least $\gg_{\eta,\epsilon,K}N^{1-\epsilon}$ endpoints in $[N,2N)$ have the same minimum at least $K$, for all sufficiently large $N$. Choose $d=\lfloor cL\rfloor$ with $0<c<\min(\eta,\epsilon)/(10K)$. Prescribe $K$ disjoint blocks in the same band. A complete residue system is available and $K(d+1)<\epsilon L$ digits are prescribed. Now take $X=P2^{d/2}$. The [unconditional fixed-ratio mismatch theorem](GILBREATH-LOG-MISMATCH.md) applies since $P\le X^{1-c/4}$ for large $L$, and all four ranks lie between $P$ and $B/2$ by prime counting. This proves (8) on every prescribed block. The result gives no all-endpoint logarithmic lower bound.

**FINITE-EXACT.** At $n=18505$ the four powers $2,16,128,4096$ pass (8) with $d=2$, using the two ranks $P,2P$ in each case. The checker verifies disjointness of the four sets of witnessing reversed Newton terms.

## Numerical consequences

**FINITE-EXACT inputs with permanent consequences.** From the [rank table](GILBREATH-TURN-RANK.md), $B=\mathcal R=16384$ on ranks $B+1$ through $268599296$. For every wall depth $n\ge268599296$, (5) gives
$$
 P_{x-1}\ge\left\lceil(16384-\lfloor(t+2)/16384\rfloor)_+/2\right\rceil.
$$
A straight failure would need $g_n\ge8194$. On this same range (7) forces $\sum j(m_j+Z_j)\ge 2^{40}+2^{27}$ for every positive winner ending at the wall. The route estimate also holds for the shifted columns $0\le x\le16384$ of that table.

The [differenced stitched certificate](../../../research/gilbreath_differenced_stitched_rank_4096_permanent_terminal_bound_20261214.md) gives $B=\mathcal R=4096$ for all cuts with $A=4112$. For $s=n\bmod B$ the cut is exactly the rectangle on $s+1,\ldots,s+AB$ up to cyclic column permutation. Its last rank is at most $16846847$. Thus for all $n\ge16846847$ equation (5) gives $P_{x-1}\ge(4096-\lfloor(t+2)/4096\rfloor)_+$.

**FINITE-EXACT examples.** At $n=B^2$ the panel ending at $n$ uses precisely labels 1 through $n$. The last column is the largest candidate $x$ left by (6) with $h=2$, using the measured maximum half-gap. These are necessary constraints, with no assertion that a failure exists.

| $B$ | $n$ | $G$ | $\mathcal R$ | $x$ at most |
|---:|---:|---:|---:|---:|
|64|4096|36|62|2305|
|128|16384|43|125|5633|
|256|65536|57|254|14593|
|512|262144|74|511|37377|

Run `python3 -B gilbreath_wall_rescue.py` in this directory. The script computes the four examples, exercises (1) and the wall bounds on all 21,840 tapes of lengths 2 through 7 over $\{0,1,2,3\}$ including 80 first failures, and checks (7) on all 65,536 combinations of nine labels and seven path steps. The large permanent inputs come from the linked certificates.
