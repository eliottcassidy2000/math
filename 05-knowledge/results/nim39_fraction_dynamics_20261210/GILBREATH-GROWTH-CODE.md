# A growth test across columns reaches 1.10 times the binary log-log depth

**PROVED using the prime inputs of [adjacent splits](GILBREATH-SPLIT-ENTROPY.md).** Write $g_i=(p_{i+1}-p_i)/2$ for consecutive odd primes, $A_{t,i}=(D^t g)_i$ for adjacent absolute differences, $L=\log X$ and $U=\log_2 L$. Put $\gamma=10^{-24}$. In any interval of length $X^\epsilon\le H\le X$ in $[X,3X]$ containing $(1+o(1))H/L$ primes, use all readings supported inside the interval. For sufficiently large $X$ the following hold simultaneously for all integer depths
$$
                         0\le d\le 1.10 U.
$$
* At least a fraction $\gamma$ of the row-$d$ cut escapes any $\lfloor U^2\rfloor$ integer centers with tolerance $L^\gamma$.
* The same fraction escapes any one residue class modulo any integer $m\ge L^{1-\gamma}$.

The depth improves the 1.01 constant of the linked result. The escape fractions and widths here are smaller. As there, one may take every window at exponent $17/30+\epsilon$ or almost all at $2/15+\epsilon$, for fixed small $\epsilon$, with the prime counts cited in that note.

In particular if a winner with height $h>1$ has no positive payment after row $d$ through its apex, and the row-$d$ support contains this cut, [the route gcd](GILBREATH-ROUTE-GCD.md) makes every entry a multiple of $h$. Necessarily $h<L^{1-\gamma}$, and at least $\gamma$ of this cut is at height $\lfloor U^2\rfloor h$ or higher by taking centers $0,h,\ldots,(\lfloor U^2\rfloor-1)h$. Thus even a single silent winner in this range requires many large heights. A long $\{0,3\}$ strip across such a window is impossible. Small odd divisors with unrestricted lifts and deeper entrance times remain **OPEN**.

## The underused observation

A rise $x_{t+1}>x_t$ in one column forbids a minus followed by a plus in its left neighbor. A fast rise $x_{t+1}>2x_t$ forces an ordinary rise there one tick later if that first sign was minus. These are integer statements. A zero row has neither event. The task is to force enough rises when a family of raw words uses almost all its available information.

The [Collatz prefix occupancy argument](../../../research/collatz-all-prefix-entropy-occupancy-log-gain.md) groups starting times by contraction of the interval of possible inputs. Here the interval contracts at each informative comparison. We charge a start whose threshold remains unresolved to a long stretch with few informative comparisons. Several starts can use the same stretch, so we retain the actual dates of the contractions. This imports an operation on prefix intervals only. There is no dynamical conjugacy.

## Many orientations require many rises

Use the right-to-left exposure of [adjacent splits, §1](GILBREATH-SPLIT-ENTROPY.md). Take any law on words in $[0,B]^{k+d}$ of nonnegative integers. In each column $0\le i<k$ write $x_t=A_{t,i}$, $y_t=A_{t,i+1}$, and expose signs at $0\le t<d$. Minus means the left input is smaller. At ties start that column at $g_i+1/2$ against the unchanged integer drivers. This changes each reading by exactly half in magnitude and preserves every strict comparison.

Given the right columns and earlier signs let $P$ be the probability of minus. Use also the reference $Q$, its probability under length on $[0,B+1]$ conditioned on the earlier signs against these drivers. At time $t$ the image interval has positive integer length $W_t$, and each branch acts by an isometry. Write $h$ for binary entropy in the proof below. With all averages over $n=kd$ sites and the given law, put
$$
 S=\mathbb E h(P),\quad C=\mathbb E K_2(P\mid Q),\quad
 M=\Pr(\text{minus}).
$$
**Deterministic entropy bound.** If $C\le10^{-20}$ and $k,d$ are sufficiently large, then $S<0.908$. There is no restriction on $B$.

Set $\eta=10^{-4}$. A split is good if $\eta<Q<1-\eta$. Let $J$ denote the fraction of other splits in expectation. Logarithms used for the entropy calculation are binary. For $R=1,2$ write $G_R$ for the frequency of $x_{t+1}>R x_t$. Let $F$ be the frequency of a minus together with $y_{t+1}>2y_t$. We first show
$$
 G_1\ge (M-J+F)/2-0.0004,\qquad
 G_2\ge (M-J)/3-0.0004.                                      \tag{1}
$$

Test a time $t$ immediately after a good split. Its perturbed current interval starts at zero. The integer rise is exactly $x_t<y_t/(1+R)$. Under uniform length the fraction below that threshold is at least $Q/(1+R)$. To transfer the test to the actual law, expose the next $r=10^{10}$ signs, beginning at $t$. Skip boundary times, of proportion $O(r/d)$. These signs partition the current interval into intervals of integer lengths. Accept if a whole piece lies below the threshold by strictly more than $1/2$, ignoring measure-zero endpoints. This test certifies the integer rise. Under length the loss from the threshold fraction is at most
$$
              2\eta+\Pr_{\rm length}(W_{t+r}>\eta W_t).
$$
Indeed the long pieces can all be discarded. If a short piece exists then $1/W_t\le\eta$. The half-unit margin and the one short piece possibly crossing the adjusted threshold cost at most $2\eta$ together.

The mean conditional total variation for these $r$ signs is at most $\sqrt{r C\ln(2)/2}<0.000006$ by the relative entropy chain rule and Pinsker, averaging with denominator $n$. Each split is charged at most $r$ times. Thus both acceptance and the long-piece probability transfer at this cost each. On any actual path, a long piece has fewer than 100,000 good splits among the $r$ signs since $(1-\eta)^{100000}<\eta$. Partition the possible dates $t$ in each column into blocks of $r$. At most 100,001 long-piece starts immediately following a good split occur per block. All their preceding good dates except the first are seen from the first such start. Their mean contribution is at most $100001/r+o(1)$.

Replacing $Q$ by $P$ costs at most $\sqrt{C\ln(2)/2}$ in mean. The starts after other splits lose at most $J/(1+R)$ in the lower bound. For $R=1$, a preceding event counted by $F$ gives $x_t\le y_{t-1}<y_t/2$ with certainty. It is measurable at the start of this test. Use certainty instead of the threshold estimate on that set, gaining at least $1/2$ per event even if the preceding split was bad. These bounds give (1).

## The two comparisons as a weighted sign code

Take rational constants $p=0.4663$, $a=0.7828$, $b=0.7542$, and put
$$
 w=a^{-1/6}b^{-1/3},\qquad v=a^{-1/2},\qquad z=wp.
$$
In a column start in the free state. Move to the forced state exactly when a minus occurs together with $y_{t+1}>y_t$. In this case $x_{t+1}\le y_t<y_{t+1}$, so the next sign must be minus. Give the two states weights $1,z$ respectively.

Use sign weights $p,1-p$ for minus and plus. Multiply by $v^{-1}$ on the event counted by $F$, and by $w$ for a bad split. Multiply also by the next state weight divided by the current weight. In the three cases $y_{t+1}\le y_t$, $y_t<y_{t+1}\le2y_t$, $y_{t+1}>2y_t$ set the allowance to $1,a,b$ respectively.

* At a free good split the summed weights are $1,1-p+pz,1-p+pz/v$, within the allowances.
* At a forced split only minus is possible. Even with the bad multiplier the weights are $1,z,z/v$, within the allowances.
* At a free bad split each individual weight is within the allowance since $w\max(p,1-p)<b$.

At each ordinary split the conditional entropy plus the mean log weight is at most the log allowance by the log-sum inequality. At bad splits allow an extra $h(P)$. Its total contribution divided by $n$ is below $0.0015$. In fact $\mathbb E[1_{\rm bad}\min(P,1-P)]\le\eta+\sqrt{C\ln(2)/2}$, so concavity applies. The state ratios telescope. The right-neighbor rise counts differ from the corresponding current-column counts by at most $1/k$. Hence with binary logs,
$$
 S\le-M\log p-(1-M)\log(1-p)
 +G_1\log a+G_2\log(b/a)-J\log w+F\log v+0.0015+o(1).
$$
Inserting (1) cancels both $J$ and $F$. This leaves
$$
 S\le\max\{-\log(pw),-\log(1-p)\}
       +0.0004\log(1/b)+0.0015+o(1)<0.908.
$$
The forced transition alone would lose the improvement from the fast rises. The preceding good split is needed to reset the lower endpoint, and the later signs are needed to pass from interval length to actual probability.

## Returning to the prime tape

Take $k=\lceil U^3\rceil$, $B=\lceil LU^{10}\rceil$, $\delta=10^{-22}$. Any family of at most $2^{\delta kU}$ possible length-$k$ words at the output of $D^d$ has at most $2^{(1-\delta)kU}$ preimages of length $k+d$ in $[0,B]$. Otherwise use the uniform law on those preimages. The two costs from [adjacent splits, (2)](GILBREATH-SPLIT-ENTROPY.md), in averaged units, give
$$
 dS\ge(1-2\delta-o(1))U,\qquad d(S+C)\le(1+o(1))U .
$$
The first inequality also rules out $d=0$ directly by counting. Since $S\le1$, $d\to\infty$ and $C<10^{-20}$ eventually. But $1.10\cdot0.908=0.9988$, contradicting the first bound.

Now apply [the layout count in §4](GILBREATH-SPLIT-ENTROPY.md) unchanged. The bounded words violating either escape test at fraction $2\gamma$ cost at most $(3\gamma+o(1))kU$ bits in each of the two families. The sieve cost per bounded input is $H2^{-(1-o(1))kU}$, and $\delta>3\gamma$ is a fixed constant. Gaps exceeding $B$ spoil only $O(H/(LU^7))$ starts. Sliding these tests gives the stated proportions. This proof is asymptotic and supplies no practical numerical onset.

[Exact checks](gilbreath_growth_code.py) run with `python3 -B gilbreath_growth_code.py`. They verify the rational margins and check the forced and fast implications on all nonnegative initial triples through height 40, with both half-unit perturbation directions where admissible. The checks do not assume the primes generate random signs.

Both ordinary and optimized Python runs pass. The 136,161 triples with perturbation include 5,320 forced signs and 2,366 transferred rises. Checker SHA-256 is `6ca1b18d6b11f55088bbcb0bb560481a7a4bdd332afb92710c58e8de30d77a6e`.
