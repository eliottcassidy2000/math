# Adjacent folds force entropy past the one-bit depth

**PROVED with a finite rational inequality.** Let $L=\log X$ and $U=\log_2 L$. Take half-gaps $g_i$ between consecutive odd primes, $A_{t,i}=(D^t g)_i$ and $Dv_i=|v_i-v_{i+1}|$. For the first time **in the argument below** the input needed to count possible orientations also constrains the orientations of the next column.

For any fixed sufficiently small $\epsilon>0$ take **every** interval $(x,x+H]$ with $X\le x\le 2X$, $H=X^{17/30+\epsilon}$. For each depth
$$
                   0\le d\le 1.01\log_2\log X                         \tag{1}
$$
take the whole row-$d$ cut supported there. For all sufficiently large $X$, simultaneously:

* At least $10^{-5}$ of this cut escapes **any** $\lfloor U^2\rfloor$ integer centers with tolerance $L^{1/100000}$. In particular this forces a positive fraction of breaks of every $\{0,h\}$ strip, including $h=3$. A strip is being tested on the **whole** cut.
* The gcd of the cut is positive and $<L^{1-1/100000}$. Even more, at least $10^{-5}$ of the cut is outside **any one** residue class modulo any integer $m\ge L^{1-1/100000}$.
* Both assertions also hold in intervals of length $X^{2/15+\epsilon}$ wherever the same prime density $H/L\,(1+o(1))$ holds, hence outside an exceptional set of starts of measure $o(X)$.

The stronger formulation below bounds all families of short height words with low description cost. This extends the [local escape argument](../../../research/gilbreath_growing_depth_unconditional_local_palette_escape_20261214.md) in depth, with much smaller explicit escape fractions. The comparison is to the entropy cost $d$ **bits per appended gap** in the [shallow palette sieve](../../../research/gilbreath_actual_prime_loglog_depth_small_alphabet_sieve_20261214.md). At $d=U$, this alone consumes the full leading $\log_2 L$ sieve saving. The [path-graph saving](../../../research/gilbreath_inverse_path_spectral_harmonic_saving_20261214.md) uses tall marks relative to a common cap. Here no relative height, positive density of tall marks, or conjectural gap ceiling is required.

Small odd common divisors with arbitrarily many different multiples remain possible under these bounds. A literal strip and a common divisor are different targets. The result does not settle Gilbreath.

## 1. Two costs of recording one column

First use an arbitrary distribution on integer words $g$ in $[0,B]^{k+d}$ with $W$ the first $k$ entries of row $d$. All entropies below are in bits. Expose the final $d$ gaps, then the remaining gaps from right to left. Within the exposure of $g_i$ record the $d$ signs from time 0 upwards. For this single column the drivers $y_t=A_{t,i+1}$ are fixed by what is already exposed. Write $x_t=A_{t,i}$. Use a minus sign for $x_t<y_t$, plus for $x_t>y_t$. To choose ties perturb just this column's starting value to $g_i+1/2$ and use its signs under the **unchanged integer drivers**. At each time the perturbation is plus or minus a half. Every strict comparison is preserved. With the terminal integer $W_i$, the signs recover $g_i$ by $x_t=y_t\pm x_{t+1}$ even at ties.

At a decision $(i,t)$ let $P$ be its conditional probability of minus, given all raw gaps to the right and this column's previous signs. Independently calculate the fraction $Q$ of the still possible starting interval that would choose minus under **uniform length** on $[0,B+1]$. After the earlier decisions the possible values at time $t$ fill an interval $[a,b]$ with integer endpoints up to boundary conventions. The chosen map on each branch is an isometry. Thus
$$
 Q=\frac{\max(0,\min(b,y_t)-a)}{b-a}.
$$
All lengths along an observed path are positive integers. Call the split proper if $0<Q<1$. A proper split resets the image's lower endpoint to zero for either sign. An improper split can leave a positive lower endpoint.

Put $n=kd$, $S=\sum\mathbb E h_2(P)$ and $C=\sum\mathbb E K_2(P\mid Q)$, with sums over the $n$ decisions. Here $h_2$ denotes binary entropy and $K_2$ Bernoulli relative entropy in bits. The chain rule and the column reconstruction give
$$
 S\ge H(g)-d\log_2(B+1)-H(W),\qquad S+C\le k\log_2(B+1).               \tag{2}
$$
For the first inequality the leftover conditional cost of $W_i$ is at most its entropy conditioned on $W$ to its right, which is determined by those right gaps. For the second, the product of the successive uniform probabilities along one column is its final length divided by $B+1$, hence at least $1/(B+1)$. Average the negative log of this product. No independence between decisions is used.

Write $e_{it}=|Q_{it}-1/2|$. The elementary inequality $K_2(p\mid q)\ge 2(p-q)^2/\log 2$ follows from the second derivative in $p$, with endpoints by limits. The triangle inequality in mean square gives
$$
 \frac1n\sum\mathbb E e_{it}^2
 \le \frac{\log 2}{2}\left(\sqrt{1-S/n}+\sqrt{C/n}\right)^2 .          \tag{3}
$$
Near maximum sign entropy and near exhaustion of the available input length would therefore force almost all splits close to halves.

## 2. A local obstruction to consecutive midpoint splits

For a fixed tape count the adjacent sign patterns $-,+$ in column $i$ at times $t,t+1$ with $1\le i<k$ and $1\le t\le d-3$. Denote the count by $T$. Then
$$
                         \sum e_{it}^2\ \ge\ T/50.                     \tag{4}
$$

For one such event consider column $i-1$ at times $t-1$ through $t+2$, and $i$ at times $t-1$ through $t+1$. If any split is improper, charge $1/50$ to one such split. A site can be used at most four times, because starts of $-,+$ in one column are nonadjacent. Its available square is $1/4$.

Otherwise let $p,u,v$ be the three consecutive fractions at $i-1$ from time $t$ and $z=Q_{i,t+1}$. Let $f\in\{p,1-p\}$ and $g'\in\{u,1-u\}$ be the first two retained length fractions there. Because of properness **including the preceding time**, the three drivers for that left column, in units of its time-$t$ interval length, are exactly
$$
                        x_t=p,\quad x_{t+1}=fu,\quad x_{t+2}=fg'v.
$$
In the same units, $y_t=x_t+x_{t+1}$ and $y_{t+1}=x_{t+1}-x_{t+2}$. The minus choice at column $i$ retained length $y_t$ in these units. Consequently
$$
                         z=\frac{f(u-g'v)}{p+fu}.                    \tag{5}
$$
At three exact halves this would be $1/6$. The quantitative statement used here, with $\delta(r)=|r-1/2|$, is
$$
  33\delta(p)^2+50\delta(u)^2+17\delta(v)^2+50\delta(z)^2\ge2 .         \tag{6}
$$
Divide by 100 and charge these costs. In the left role of a proper site only $p,v$ can overlap, with combined coefficient $0.50$, or it can serve as $u$ alone. In the right role it is $z$ at most once. This proves (4).

**FINITE-EXACT proof of (6).** Write $a,b,c$ for the first three deviations. The right side of (5) is nonnegative and bounded above by
$$
 R(a,b,c)=
 \frac{(1/2+a)((1/2+b)-(1/2-c)(1/2-b))}
 {(1/2-a)+(1/2+a)(1/2+b)}.
$$
Indeed increase $f,u$, decrease $p,v,g'$ independently to their allowed extremes, using monotonicity where the numerator is nonnegative. The bound increases in $a,b,c$. Cover $[0,1/2]^3$ by rational boxes. In each box use the lower corner in the first three costs and $\max(0,1/2-R)$ at the upper corner for the fourth deviation. Accept when their weighted sum is at least two. Otherwise bisect the side of greatest weighted length with weights $(3,4,2)$, taking the first tie. The [exact checker](gilbreath_split_entropy.py) terminates with 11,565 accepted boxes covering the original cube, without rounding any inequality.

## 3. Counting all low-description output families

Set $k=\lceil U^3\rceil$, $B=\lceil L U^{10}\rceil$. Uniformly for $d$ in (1), let $\mathcal W$ be **any** family of length-$k$ output words with
$$
                       \log_2|\mathcal W|\le 0.00004 kU.
$$
The number of input words in $[0,B]^{k+d}$ producing a member is at most
$$
                        2^{(1-0.00004)kU}                             \tag{7}
$$
for sufficiently large $U$. Suppose the contrary and take the uniform distribution on those inputs. As $\log_2(B+1)=U+o(U)$, (2) gives
$$
 S\ge(1-0.00008-o(1))kU,\qquad C\le(0.00008+o(1))kU .
$$
In particular $d\ge(1-0.00008-o(1))U$ since $S\le kd$. This also disposes of $d=0$. Now $1-S/n<0.0100$ and $C/n<0.0001$ eventually. The upper bound in (3) is below $0.0042$.

On the other hand, all signs together have entropy at least $S$ since forgetting the actual right gaps only increases conditional entropy. Encode each column by its first sign and its change indicators. If $\rho$ is the overall expected fraction of changing adjacent pairs, subadditivity and concavity give
$$
                    S\le k+k(d-1)h_2(\rho).
$$
As $h_2(0.43)<0.99$, we have $\rho>0.43$ eventually. In each column the two switch directions alternate. Dropping the first column and the two boundary times costs $O(k+d)$ switches, so $\mathbb E T\ge(0.215-o(1))n$. This contradicts (3) by (4), proving (7). The finite calculation compares $43^{43}57^{57}2^{99}$ with $100^{100}$ for the entropy inequality. The slack in (3) also follows from $\log 2<0.694$.

**Why the two costs matter.** The sign bound by itself gives no improvement when $d\ge U$. Uniform interval lengths alone leave a sawtooth with many small equal branches possible. In adjacent columns the current heights of one are the exact drivers of the preceding one. Identity (5) makes the two saturations incompatible.

## 4. Transfer to actual primes

Consider any physical interval of length $X^\epsilon\le H\le X$ in $[X,3X]$. First count blocks of $k+d$ half-gaps with all $k+d+1$ prime endpoints inside. The number of starts containing a gap above $B$ is $O((k+d)H/B)=O(H/(L U^7))$, by disjointness of consecutive gaps and the number of windows meeting one. For remaining starts use (7).

For each bounded word the tuple of $s=k+d+1$ offsets begins at zero, is strictly increasing for a possible prime word, and has diameter at most $2sB$. The [uniform Selberg layout bound](../../../research/gilbreath_actual_prime_loglog_depth_small_alphabet_sieve_20261214.md) with $z=H^{1/20}$ gives
$$
 H\left(\frac{C_\epsilon s\log(2s)}L\right)^s
 \prod_{\substack{p\mid\mathcal D\\p>s^3}}(1+s/p)+O(H^{3/10}),
$$
where $\mathcal D$ is the product of all pairwise differences of the offsets. This is an upper bound without requiring consecutiveness. As $\log\mathcal D=O(s^2 U)$ the log of the extra product is $O(U)$ even by counting prime divisors trivially. The main term per word is $H\,2^{-(1-o(1))kU}$. Since $kU=O(U^4)=o(\log X)$, summing over (7) gives $o(H/(L U^7))$ bounded starts. Thus even allowing the large gaps, the number is $O(H/(L U^7))$ uniformly for any such family. The family can depend on the physical interval but must cover the proposed observations jointly. This bound does not assert that every polylogarithmic run is impossible.

Use $\gamma=10^{-5}$. Two choices of joint families suffice:

* In $[0,B]$, the words with all but at most $2\gamma k$ entries within $L^\gamma$ of at most $\lfloor U^2\rfloor$ integer centers. The centers can vary per word. Those actually used lie in $[-L^\gamma,B+L^\gamma]$, so naming them costs $O(U^3)$ bits. Naming the exceptional sites costs at most $k$ bits. The remaining letters cost at most $(\gamma+o(1))U$ each and exceptions at most $(1+o(1))U$ each.
* Words satisfying one congruence on all but at most $2\gamma k$ entries, with any modulus $m\ge L^{1-\gamma}$. If $m>B$ the congruence selects at most one value. Otherwise name the modulus and residue in $O(U)$ bits. Each constrained letter has at most $1+B/m$ possibilities, again at most $(\gamma+o(1))U$ bits per letter.

Both families fit the limit in (7) because $3\gamma<0.00004$. If the full window contains $(1+o(1))H/L$ primes, slide the short tests along its cut. Except for $o(H/L)$ starts every short block needs more than $2\gamma k$ escapes for any single proposed catalog or residue class. Each escape belongs to at most $k$ short blocks. Thus the whole cut needs at least $(2\gamma-o(1))H/L$ escapes. This proves the claims, including the gcd statement since a wholly zero cut would obey every congruence.

**CITED for the two physical scales.** Use [Guth and Maynard, Corollaries 1.3 and 1.4](https://arxiv.org/html/2405.20552v2#S1) as in the [earlier local escape theorem](../../../research/gilbreath_growing_depth_unconditional_local_palette_escape_20261214.md). The deterministic entropy proof and the physical occurrence upper bound do not require the prime-density lower bound. For simultaneous depths the same density condition suffices, and the exceptional-start estimate inside each window can also be summed over $O(U)$ depths.

## Checks and limits

Run `python3 -B gilbreath_split_entropy.py` in this directory. The [checker](gilbreath_split_entropy.py) uses rational arithmetic for the box proof. It also checks signed reconstruction, remaining lengths and (4) on all $3^8$ words of length eight over $0,1,2$ at depth five and 1,500 seeded integer words of length 18 at depth nine. It sees 22,973 indicated switches, including 3,862 with all seven splits proper. The adjacent test has to retain the previous interval endpoints. After a forced branch the image may begin above zero, in which case a ratio of driver heights alone can give the wrong conditional length.

**OPEN.** The result forces actual escapes even when the intermediate rows are unmarked. It gives neither a positive density of payments **on one winner** nor any unbounded-depth cooling estimate for an entire prime prefix. To leverage a zero-payment route before a maximum is reached, one would need to exclude a sparse set of residues modulo a **small** odd number with unrestricted lifts. After a maximum is reached, the central problem is to force the exact-height escape on rows much deeper than (1).
