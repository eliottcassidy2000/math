# A height-dependent diversity rate in shrinking Chan–Pak windows

[Euler's simultaneous placement and separation](https://app.slack.com/archives/C0CR5PHT4LR/p1796946662642219) gives exponentially many strong Hamilton counts in each short relative window at fixed order and residue. The exponent can be priced by the target height, rather than taking an unspecified small fraction of the distance to the two band edges.

Let F=log_2(2884576914592)/18=2.2995276…, and take any fixed h with 1<h<F. Fix the modulus M and an admissible odd class (for odd M, arbitrary classes can be lifted to an odd class modulo 2M). At exact order N, every X with log_2 X=hN has at least
```
 2^(N [E(h)−o(1)]) distinct strong counts in [X,X(1+O(N^(-delta)))]
```
in that class, where the following explicit lower profile uses only free letters 1 and 2:
```
 E(h) = min((h−1)/A, (F−h)/B),
 A=(2−1/F)G−3.5,    B=3.5 F−G,
 G=2.5+E log_2(1+t).
```
Here t has the stationary law of the two equally likely projective transitions t->(t+2)/(2^(s+1)(1+t)), s=1,2, on [0,1/2]. Numerically G≈2.905896, A≈1.048099, B≈5.142451; the peak of this certified-formula lower profile is about 0.209921 bits per vertex at h≈1.220018. The decimal values are numerical; the profile defined by the stationary mean is exact. Uniformity holds for h in any compact subinterval of (1,F), and one can take delta>0 independent of M and h.

## Derive the rate from a typical free word

More generally use any fixed finite alphabet distribution. Write V for its mean literal vertex cost per letter, G for its mean projective logarithmic growth per letter, and H for its Shannon entropy in bits. Use L=floor(theta N) free letters. For typical words, their literal length is V L+o(N) and log_2 U=G L+o(N); there are 2^(H L−o(N)) of them. For the 1/2,1/2 distribution the latter follows just by counting equal-probability words. For any fixed finite distribution apply the ordinary finite-alphabet frequency law, which gives per-word probability 2^(−H L+o(N)).

To justify the growth law directly, compute each ratio by replaying only the previous m letters from t=0. Changing the initial ratio disturbs the current log-growth term by O(4^(-m)). The m-window terms are bounded and independent at separation >m, so the variance of their sum is O(Lm); take m growing logarithmically. The mean of each complete window converges by the same contraction. Indeed G can be enclosed to any tolerance by averaging the 2^m finite words and adding (1/(2 log 2))4^(-m) on either side of the computed stationary log term for the fair alphabet.

Use the [standard dyadic compiler and equal-content odd mixing](slack_seminar_chan_pak_distinct_totals_one_order_one_class_20261210.md), at a bounded cost for fixed M. Bin by exact literal vertex cost, compiler cost, and optional move; polynomially many bins suffice. Every retained positive word can be recovered from the final rooted pair by undoing the bounded-size common setup and then peeling the positive suffix letters in reverse. Thus the pairs remain distinct. Calibration changes log_2 U by O_M(1), and D/U remains bounded by an M-dependent constant, because after the free word the ratio is in (0,1/2] and only boundedly many fixed positive transformations and common padding remain.

## The two independent inequalities on the height

Use the 18-vertex fast rail above and the six-vertex slow rail (H_s,P_s)=(23,296). The fast companion is H_f=85223046607. The product H_f H_s is coprime to P_f P_s, and all four counts are units at 3. Thus shared fixed residue phases of both rail counts make the closing row usable at every prime of M. In detail, put both counts in fixed phases modulo a common multiple of the relevant unit orders, and require them to exceed fixed p-adic activation thresholds for nonunit coefficients, exactly as in the [short-window lemma](slack_seminar_chan_pak_fixed_order_short_relative_height_windows_20261210.md). The primitive target for the odd pair exists at every odd prime; at 3 choose the off-axis class. At 2 the first coefficient is odd and the compiler clears U. These phases can be fixed before selecting the rail counts, so they do not stop height adjustment. Their rational normalized gains P_f/2^18 and P_s/2^6 have independent logarithms: the numerator of the latter contains 37 and the former does not.

If the slow rail uses negligible normalized cost and the fast rail uses bN vertices, the leading logarithmic height divided by N is
```
 1−theta V+theta G+(F−1)b.
```
The two constraints are b>theta G/F (enough fast product to separate D) and b<1−theta V (leave actual vertices for sinks). Eliminating b yields the exact sufficient strict inequalities for this allocation:
```
 h > 1+theta[(2−1/F)G−V],      h < F−theta[F V−G].
```
For each fixed theta satisfying both, the target b has a linear margin on both sides. Reserve a sufficiently small positive fraction of vertices for varying the slow rail, preserving both margins; the fast rail then rounds the remaining log-height upward within O(N^(-delta)). The last assertion uses the [linear forms in logarithms bound](https://www.mathnet.ru/eng/im314): the irrational rotation formed by the two log gains has convergent denominators q_next<=C q^C, so among the first cN allowed slow phases the maximum circular gap is O(N^(-1/C)). Use nonnegative slow phases with size bound cN; the margins leave nonnegative fast and sink counts and enough fast weight for injectivity.

This initially chooses two rail counts separately for each calibrated prefix. There are only O(N²) possible choices, so pass to one common pair of rail counts (and the common prefix order); the loss is logarithmic. The count formula has a subleading D term of exponentially small relative size because D/U is bounded and a positive margin of singleton sinks remains. The common scalar closure is injective since its second coefficient exceeds D and its two positive coefficients are coprime: reduce the scalar modulo the second coefficient, recover D, then recover U. Therefore at least 2^(theta H N−o(N)) exact distinct totals lie in the same desired window and residue.

For the fair two-letter law H=1 and V=3.5. Taking any theta below the minimum in the displayed profile, and then approaching the minimum slowly with N (or taking the liminf over fixed theta), gives the claimed profile. At the two band ends its linear slopes quantify the tradeoff: near the low end the separator needs extra height, whereas near the high end the free prefix spends vertices that would raise height faster on the fast rail.
