# The parity of the first gate and a half-threshold for Problem 1

**PROVED for the single seed.** For a four-read Nim rectangle, walk west and back one time step at a time. Count a gate if an odd number of its four OR outputs are one. On almost every random binary tape, all rectangles using sufficiently high positions cross arbitrarily many such gates. The four-read sign is the parity sign of their count. At a uniformly sampled counted gate the incoming sign is asymptotically fair. This leaves a concrete **OPEN** endpoint problem. At the *first* such gate, is the incoming sign fair?

For nonperiodicity alone, much less cancellation would suffice. On certain widely spaced digit groups every eventual period forces a signed bias **strictly greater than $1/2$** in the limit inferior. Even a subsequence with signed bias tending to $1/2$ would exclude all periods. The spacing matters.

## Uniform loss, without averaging out an axis

Use the notation of [the gate argument](RULE30-NIM-GATE.md). Couple origins $t_k$ below $2^k$ by taking the low $k$ bits of one infinite fair tape. For four distinct digit positions $i,i',j,j'<k$, the four times are
$$
 \mathcal T=\{t_k\oplus 2^u\oplus2^v: u\in\{i,i'\},\ v\in\{j,j'\}\}.
$$
Take the XOR of the four compared OR bits at depth $r$,
$$
 g_r=\bigoplus_{T\in\mathcal T}G_r(T),\qquad
 G_r(T)=a_{T-r}(1-r)\vee a_{T-r}(2-r).
$$
Use blank rows before time zero. If a time is zero also flip $g_1$ to insert its seed. Set $W_r=(-1)^{\bigoplus_{T\in\mathcal T}a_{T-r}(-r)}$. Rule 30 gives $W_{r-1}=(-1)^{g_r}W_r$. At $r=2^k$ the sign is positive. The sign at $r=0$ is the desired four-read sign.

**Uniform statement.** Almost surely, for each $M$ there are thresholds $l,k_0$ such that for every $k\ge k_0$ and every such four positions all at least $l$,
$$
                   L=\sum_{r=1}^{2^k} g_r\ge M.
$$
Indeed by the [left-edge window lemma and its tape version](RULE30-NIM-GATE.md#why-a-stop-occurs), choose a fixed window $W$ on this tape with at least $M$ active ORs near the left-front crossing of **every** sufficiently late truncation with two sufficiently high digits changed. Choose $2^l>2W+2$ above that threshold. The four dates are distinct and all congruent modulo $2^l$. Throughout this window of the largest date the three earlier ones are still outside their cones. Thus each active OR is counted. Increasing $k_0$ avoids the seed exception. This argument is uniform even over tape-dependent choices of the positions.

Write the counted depths in increasing order as $r_1,\ldots,r_L$. The signs $W_{r_s}$ alternate, ending in $+1$. Their mean is in $\{0,1/L\}$, whereas **the first has sign $-W_0$**. For independent uniform origins and any two disjoint growing digit groups, the minimum selected position tends to infinity in probability. Thus $L\to\infty$ in probability, by the uniform statement, and the mean sign at a uniformly chosen counted depth tends to zero. But $R_k=-\mathbb E W_{r_1}+o(1)$, taking the first sign as zero if the list is empty. Thus the exact obstruction is bias at the first counted depth. A list of odd length always starts positive, however long it gets. The uniform-gate result alone cannot guarantee the parity of $L$.

## Arranging the test so periodicity pays more

For each width $k$ select four positions in one residue class modulo $D_k$, where every fixed positive integer eventually divides $D_k$. The minimum position must tend to infinity. For example put $m$ equal to the largest integer with $m!\le\sqrt{k}$, take $D_k=m!$ and choose distinct multiples of $D_k$ between $k/3$ and $2k/3$. There are enough for two growing groups. They need not fill that interval. The following expectation is over uniform $t_k$ with the positions chosen independently of $t_k$.

Suppose $c$ is eventually periodic of period $p=2^a b$, $b$ odd. At large $k$ all four powers $2^i,2^{i'},2^j,2^{j'}$ have the same residue $s\bmod p$. Indeed they vanish modulo $2^a$, and their exponents agree modulo the order of $2$ modulo $b$ for $b>1$. Flipping one digit changes the date by $+s$ or $-s$ according to that digit. If the two bits at $i,i'$ are equal, the two rows agree in the periodic word. The same holds for columns. This accounts for three quarters of the origins. On the remaining quarter, the dates have residues
$$
             t_k-2s,\quad t_k,\quad t_k,\quad t_k+2s .
$$
The four fixed digits do not prevent $t_k$ from being asymptotically uniform modulo $p$, even conditional on their values. The untouched low digits already form a growing uniform interval. Dates before onset have vanishing probability.

The periodic sign word $f$ therefore gives
$$
       R_k=\frac34+\frac{1}{4p}\sum_{z\bmod p}f(z)f(z+4s)+o(1)
             \ \ge\ \frac12+\frac1{2b}+o(1).
$$
The step $4s$ has $\gcd(4s,p)=2^a$. Every cycle has odd length $b$, and the product of its successive comparison signs is positive. Each cycle has at least one agreement. This bound is sharp for a fixed step by alternating signs around each cycle except for one edge. Consequently $\liminf R_k\le1/2$ on the stated groups would settle [Problem 1](https://rule30prize.org/) by itself. The limit need not exist for this implication.

There is a version that does not ask for a mean at all. For each sufficiently large $k$ take just four fixed positions as above. If on a tape with infinitely many ones, at infinitely many widths where the two row digits agree, the first counted depth exists and has **positive** incoming sign, then the center is nonperiodic. In fact the four dates tend to infinity even after those bit flips, and an eventual period would force $W_0=+1$ by row agreement. On almost every tape one can choose the row pair to have equal digits among any three high candidate positions. Existence of counted depths is automatic there. Forcing the positive sign remains open. This statement concerns eventual periodicity only. The stronger unrestricted balance test still needs actual cancellation.
