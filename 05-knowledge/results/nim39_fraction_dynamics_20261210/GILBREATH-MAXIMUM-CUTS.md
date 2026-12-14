# Stop at the sixes and let one odd entry guard the wall

**PROVED reduction.** One way to close Gilbreath only needs the first row at each attained maximum $h\ge3$. No run estimate at height two is needed. On the first $N$ prime half-gaps, a sufficiently late failure at depth $N-1$ would require a strip of zeroes and the current maximum $h\ge3$ on its first row, containing $h$ and having length $L$ with
$$
 \boxed{h^{1/5} L \ge N^{29/50-o(1)}.}
$$
More precisely the exponent can be replaced by $29/50-\epsilon$ for any fixed $\epsilon>0$ at all sufficiently large such endpoints. In particular $L\ge N^{19/40-o(1)}$. The proof applies to any sufficiently late nonbinary wall cell. It can be localized to cuts strictly before depth $N^{1-\sigma}$ with a small exponent loss.

A **sufficient hypothesis**, still **OPEN**, is $h^{1/5} L\le N^{17/30+o(1)}$ on those first rows. The exponent margin is $1/75$. This difference of exponents does not measure the difficulty of the missing dynamical estimate. The [prime gcd theorem](GILBREATH-ARITHMETIC-TURNS.md) only has an unweighted $17/30$ scale on very shallow rows. In particular it cannot be substituted here.

## One cut per attained height

Use positive half-gaps $g_i=(p_{i+1}-p_i)/2$, starting with $p_0=3$. Work first with any finite nonnegative integer word of length $N$ and form shrinking rows by absolute differences. Let $T_b$ be the first row with maximum $\le b$, setting $T_b=N$ if necessary. The maximum never increases. Let $G=\max g_i$. For each attained maximum $h>b$ let $r_h$ be its first row. Use only maximal intervals in this row taking values in $\{0,h\}$ and actually containing $h$. Let $L_h$ be their largest length. Unmarked all-zero intervals may be arbitrarily long.

For one such interval $v$ let $b_i=v_i/h$ and put
$$
 \tau(v)=1+\max\{j<|v|:\bigoplus_{i\subseteq j} b_i=1\},
 \qquad \tau_h=\max_v\tau(v),
$$
where $i\subseteq j$ means binary submask. Then
$$
 T_b=\sum_{h>b}\tau_h\ \le\ \sum_{h>b} L_h. \tag{1}
$$
Omitted maxima contribute zero. Indeed a surviving maximum can pay nothing, regardless of turns. Its whole cut therefore consists of multiples of $h$ by the [gcd identity](GILBREATH-ROUTE-GCD.md). At cap $h$ this is exactly a binary strip scaled by $h$. On such a strip the absolute-difference evolution divided by $h$ is Pascal XOR. The last nonzero depth on the entire strip is the last nonzero left Newton coefficient. One direction is immediate. For the reverse, every cell in a given row can be recovered by XOR of left-edge cells in that and later rows, using $S=1+\Delta$. This is the [arbitrary-cap survival calculation](../../../research/gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md) applied afresh at each change of maximum. The successive exact lifetimes partition the time through $T_b-1$. This use of a true row maximum is essential. A six surrounded by higher values can have ancestors at twice its height.

**Spatial qualification.** If $r=T_2<N$ and $j$ is the first odd position in row $r$, every wall cell of depth $r+j$ through $N-1$ is binary. Its row-$r$ interval contains that odd entry, whereas a surviving 2 would require all entries even. In any column the identical test works if the interval starting there contains a one. The initial wall segment may be checked directly. There is no need to wait for the last isolated four anywhere in the array.

## What an actual prime failure would force

Fix $\sigma>0$ small. If $T_2\le N^{1-\sigma}$ and the prime apex were at least two, it would be two. All entries of row $T_2$ would be even. For the least dyadic $Q\ge\max(1,T_2)$ the whole gap-bit word then has period $Q$, by $\Delta^Q=1+S^Q$. This contradicts the [unconditional mismatch theorem](GILBREATH-LOG-MISMATCH.md) at large $N$. More generally the same proof excludes every orange cell of this prefix with $x\le N^{1-\eta}$ and $t\ge cN$, for fixed $\eta,c>0$. Take only its row-$T_2$ interval. A surviving two would give period $Q$ on $[x,x+t]$, which contains a [fixed power band](../../../research/gilbreath_mismatch_in_every_fixed_log_rank_band_20261214.md) with upper exponent strictly between $\max(1-\sigma,1-\eta)$ and 1 and lower exponent greater than $1-\eta$.

Thus any such failure has $T_2>N^{1-\sigma}$. Restrict (1) to maxima first seen **before** $N^{1-\sigma}$. Write $B_\alpha$ for the largest $h^\alpha L_h$ among those $h\ge3$, with zero for an empty list. For $0\le\alpha<1$,
$$
 N^{1-\sigma}\ \le\ \sum_{r_h<N^{1-\sigma},\,h\ge3}\tau_h
 \ \le\ B_\alpha\sum_{h=3}^G h^{-\alpha}
 \ \ll_\alpha B_\alpha G^{1-\alpha}. \tag{2}
$$
The bound even holds with $\tau_h$ in place of $L_h$ in $B_\alpha$. A shorter test may truncate every such lifetime at the time still needed to reach $\lceil N^{1-\sigma}\rceil$. At $\alpha=1$ the sum costs $O(\log(2G))$.

**CITED.** [Baker, Harman and Pintz, Theorem 1](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=1) and prime counting give $G\le N^{21/40+o(1)}$. Thus at $\alpha=1/5$, a failure requires $B_\alpha\ge N^{29/50-\sigma-o(1)}$. The same maximizing strip has length at least $N^{19/40-\sigma-o(1)}$. Let $\sigma$ be arbitrarily small for the opening statement. In particular an upper bound of $N^{17/30+o(1)}$ on $B_{1/5}$ **just for $r_h<N^{99/100}$** suffices, since
$$
 \frac{17}{30}+\frac{21}{40}\frac45=\frac{74}{75}<\frac{99}{100}.
$$
This is a conditional implication to eventual Gilbreath. An effective cutoff and the initial segment would still be needed for all depths.

**Parameter trade.** If $G\ll N^\nu$ and $L_h\ll N^\lambda h^{-\alpha}$ on the tested rows, it suffices that $\lambda+(1-\alpha)\nu<1-\sigma$. For unweighted full gcd-one windows this uses $\lambda+\nu<1$ by choosing $\sigma$ small. Compare the [previous sufficient budget](../../../research/gilbreath_conditional_dynamical_gcd_window_exponent_budget_20261214.md) of $\lambda+5\nu<1$ obtained through a different inverse theorem. For the full slope $x\ge3t$, include $h=2$ with the same bound. Then $T_1=o(N)$ directly, so a sufficiently late counterexample ending at rank $N-1=x+t$ is impossible because $x<3t$ implies $t>(N-1)/4$. For the wall the entire height-two estimate disappears.

## Almost every sampled row would have to fail

**PROVED stronger necessary condition.** Use dyadic prefix lengths $N$ only. Let $R=\lfloor N^{99/100}\rfloor$ and let $h_r$ denote the actual maximum on row $r$. Call a row good when $h_r\le2$, or when every contiguous strip in $\{0,h_r\}$ containing $h_r$ has length strictly below
$$
 b(h_r)=N^{17/30}h_r^{-1/5}.
$$
A nonbinary wall cell at **any** depth in $[N/2,N)$ at sufficiently large $N$ forces
$$
 \#\{0\le r<R:r\text{ good}\}\ \le\ N^{74/75+o(1)} .
$$
In other words a fraction at least $1-N^{-1/300+o(1)}$ of these rows must have such a long strip at their current maximum. The same conclusion holds if length is replaced by the exact Pascal lifetime $\tau$ of the strip, making the good-row condition easier to meet.

Indeed the prime mismatch argument gives $T_2>R$. For each attained height $h\ge3$, its remaining lifetime from a row with that maximum decreases by one per row until it disappears. It can be below $b(h)$ on at most $b(h)$ rows. By the same maximum principle on the suffix starting at that row, the lifetime is realized by a marked strip there. Sum $b(h)$ over distinct heights using the prime gap bound. The argument counts the good rows even if they cluster, and applies on **any** subinterval of these $R$ rows with the same absolute exception budget.

Consequently it would suffice to find at least $N^{74/75+\epsilon}$ good rows among the first $R$ for each sufficiently large dyadic $N$, for any fixed $0<\epsilon<1/300$. Their fraction may tend to zero. More generally, if $T_2>R$, uniform sampling of a row from this deterministic prime triangle gives a good row with probability at most $N^{-1/300+o(1)}$. No random-prime assumption enters the implication. This is a target for a count of heights and strips at **one random depth**, not a claim that the current shallow prime sieve proves it.

### Locating the obstruction on the violating path itself

**PROVED.** On the same hypotheses follow the actual winner of the alleged wall violation. Write $H_r$ for its height at row $r$. Then $H_r\ge3$ through row $R$. If it ever reached two there, all later payments would vanish. The full cut feeding the wall at that row would be even by the gcd identity, giving the forbidden dyadic period on the initial block of at least $N/2$ gaps.

For all but at most $N^{74/75+o(1)}$ choices of $r<R$, the winner must have a stretch of $\lceil b(H_r)\rceil-1$ more consecutive zero payments starting there. Indeed, each height occurs on one interval of the path, and at most $b(H_r)$ final sites on that interval can lack this many further steps. Sum as before. At each successful site there is a cut of width $\lceil b(H_r)\rceil$ containing the marked path cell, having gcd exactly $H_r$ and, after division and reduction modulo two, exactly the odd-support word generated by its directions. This last word is obtained by extending a single one one site at a time with the unique bit preserving an odd apex, as in the [periodic direction theorem](GILBREATH-PERIODIC-TURNS.md). Unlike the global maximum strip, this cut may contain $2H_r,3H_r,\ldots$. The two conclusions hold simultaneously after adding their exceptional counts, with no identification of the two locations.

## A finite experiment

**FINITE-EXACT.** Run **python3 -B gilbreath_maximum_cuts.py** with NumPy here. The [checker](gilbreath_maximum_cuts.py) exercises all 2,036 nonzero binary words through width ten and computes the following entries. The final column records $(r_h,h,L_h,\tau_h)$ maximizing $h L_h^5$ among attained heights at least three. Here $j$ is the first odd address on the cap-two row. The script checks the early wall entries directly and the remaining ones by the single odd entry. It computes intervening rows to obtain each new maximum. Only the first row with each maximum is tested for strips.

| Half-gaps $N$ | Tested rows | $\sum L_h$ | $T_2$ | $j$ | Maximizer |
|---:|---:|---:|---:|---:|---|
|256|8|17|14|0|(10,4,4,2)|
|1024|11|28|28|0|(17,5,5,5)|
|4096|26|55|50|1|(16,19,5,4)|
|16384|29|63|58|5|(25,16,5,3)|
|65536|41|106|94|4|(39,23,7,5)|
|262144|47|128|110|0|(72,19,8,8)|
|1048576|63|166|144|1|(113,14,8,7)|
|2097152|61|180|160|5|(113,25,12,7)|

At the last size the weighted obstruction is largest at height 25. The longest strip has length twelve but the maximum lasts only seven steps. The distinction between length and Pascal lifetime is useful even before the height-two cleanup. The previous [marked-divisor deadline](../../../research/gilbreath_marked_divisor_plateau_deadline_envelope_20261214.md) tracks paths from bounded seeds and allows larger competing entries. Here all seeds are included and only the current global maximum is timed.
