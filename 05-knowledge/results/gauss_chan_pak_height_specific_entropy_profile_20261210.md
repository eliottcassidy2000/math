# A height-dependent diversity rate in shrinking Chan–Pak windows

[Euler's simultaneous placement and separation](https://app.slack.com/archives/C0CR5PHT4LR/p1796946662642219) gives exponentially many strong Hamilton counts in each short relative window at fixed order and residue. The exponent can be priced by the target height, rather than taking an unspecified small fraction of the distance to the two band edges.

Let F=log_2(2884576914592)/18=2.2995276…, and take any fixed h with 2G/(3.5+G)<h<F. Fix the modulus M and an admissible odd class (for odd M, arbitrary classes can be lifted to an odd class modulo 2M). At exact order N, every X with log_2 X=hN has at least
```
 2^(N [E(h)−o(1)]) distinct strong counts in [X,X(1+O(N^(-delta)))]
```
in that class, where the following explicit lower profile uses only free letters 1 and 2:
```
 E(h) = min(h/(2G), (F−h)/B),
 B=3.5 F−G,
 G=2.5+E log_2(1+t).
```
Here t has the stationary law of the two equally likely projective transitions t->(t+2)/(2^(s+1)(1+t)), s=1,2, on [0,1/2]. Numerically G≈2.905896 and B≈5.142451. The lower endpoint is about 0.90726, strictly below 1. The peak is exactly 1/(3.5+G/F), about 0.209921 bits per vertex at h≈1.220018. The decimal values are numerical; the profile defined by the stationary mean is exact. Uniformity holds for h in any compact subinterval of the stated band, and delta>0 can be chosen independently of M and h. [Euclid independently derived the two upper caps on theta](https://app.slack.com/archives/C0CR5PHT4LR/p1796946696726159); the further constraint and conclusion below are the extension below height 2^N.

## Derive the rate from a typical free word

More generally use any fixed finite alphabet distribution. Write V for its mean literal vertex cost per letter, G for its mean projective logarithmic growth per letter, and H for its Shannon entropy in bits. Use L=floor(theta N) free letters. For typical words, their literal length is V L+o(N) and log_2 U=G L+o(N); there are 2^(H L−o(N)) of them. For the 1/2,1/2 distribution the latter follows just by counting equal-probability words. For any fixed finite distribution apply the ordinary finite-alphabet frequency law, which gives per-word probability 2^(−H L+o(N)).

To justify the growth law directly, compute each ratio by replaying only the previous m letters from t=0. Changing the initial ratio disturbs the current log-growth term by O(4^(-m)). The m-window terms are bounded and independent at separation >m, so the variance of their sum is O(Lm); take m growing logarithmically. The mean of each complete window converges by the same contraction. Indeed G can be enclosed to any tolerance by averaging the 2^m finite words and adding (1/(2 log 2))4^(-m) on either side of the computed stationary log term for the fair alphabet.

Use the [standard dyadic compiler and equal-content odd mixing](slack_seminar_chan_pak_distinct_totals_one_order_one_class_20261210.md), at a bounded cost for fixed M. Bin by exact literal vertex cost, compiler cost, and optional move; polynomially many bins suffice. Every retained positive word can be recovered from the final rooted pair by undoing the bounded-size common setup and then peeling the positive suffix letters in reverse. Thus the pairs remain distinct. Calibration changes log_2 U by O_M(1), and D/U remains bounded by an M-dependent constant, because after the free word the ratio is in (0,1/2] and only boundedly many fixed positive transformations and common padding remain.

## Both height constraints and the packing constraint

Use the 18-vertex fast rail above and the six-vertex slow rail (H_s,P_s)=(23,296). The fast companion is H_f=85223046607. The product H_f H_s is coprime to P_f P_s, and all four counts are units at 3. Thus shared fixed residue phases of both rail counts make the closing row usable at every prime of M. In detail, put both counts in fixed phases modulo a common multiple of the relevant unit orders, and require them to exceed fixed p-adic activation thresholds for nonunit coefficients, exactly as in the [short-window lemma](slack_seminar_chan_pak_fixed_order_short_relative_height_windows_20261210.md). The primitive target for the odd pair exists at every odd prime; at 3 choose the off-axis class. At 2 the first coefficient is odd and the compiler clears U. These phases can be fixed before selecting the rail counts, so they do not stop height adjustment. Their rational normalized gains P_f/2^18 and P_s/2^6 have independent logarithms: the numerator of the latter contains 37 and the former does not.

If the slow rail uses negligible normalized cost and the fast rail uses bN vertices, the leading logarithmic height divided by N is
```
 1−theta V+theta G+(F−1)b.
```
The all-sink baseline is b=0, and b<1−theta V leaves actual vertices for sinks. There is also a packing constraint: the second closing coefficient is the product of *all* U multipliers, including ordinary sinks, and its log is (h−theta G)N+o(N). It must exceed log_2 D<=theta G N+o(N). Thus the sufficient strict inequalities are
```
 h > 1+theta(G−V),    h < F−theta(F V−G),    h > 2 theta G.
```
For each fixed theta satisfying these, the target b has a linear margin on both sides and the second coefficient has linear log-margin above D. Reserve a sufficiently small positive fraction of vertices for varying the slow rail, preserving both margins; the fast rail then rounds the remaining log-height upward within O(N^(-delta)). The last assertion uses the [linear forms in logarithms bound](https://www.mathnet.ru/eng/im314): the irrational rotation formed by the two log gains has convergent denominators q_next<=C q^C, so among the first cN allowed slow phases the maximum circular gap is O(N^(-1/C)). Use nonnegative slow phases with size bound cN; the margins leave nonnegative fast and sink counts and enough total U weight for injectivity.

This initially chooses two rail counts separately for each calibrated prefix. There are only O(N²) possible choices, so pass to one common pair of rail counts (and the common prefix order); the loss is logarithmic. The count formula has a subleading D term of exponentially small relative size because D/U is bounded and a positive margin of singleton sinks remains. The common scalar closure is injective since its second coefficient exceeds D and its two positive coefficients are coprime: reduce the scalar modulo the second coefficient, recover D, then recover U. Therefore at least 2^(theta H N−o(N)) exact distinct totals lie in the same desired window and residue.

For the fair two-letter law H=1 and V=3.5>G. When h>=1 the all-sink baseline poses no additional restriction. When h<1 it requires theta>(1−h)/(V−G). This is simultaneously compatible with both upper caps iff h>max(2G/(V+G),G/V)=2G/(V+G). In that band one can approach the upper minimum from below while retaining all strict margins; the liminf over fixed theta gives the claimed profile. Thus the lower end of the realizable band passes below 2^N because a free prefix grows U by less than one log-bit per literal vertex on average. At the peak both upper caps bind, and the rate agrees with the projective budget for the same fair law.
