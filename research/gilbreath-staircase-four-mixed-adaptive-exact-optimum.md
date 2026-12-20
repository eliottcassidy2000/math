# The four-separated staircase stencil is the exact mixed adaptive optimum

The [improved stencil](https://github.com/eliottcassidy2000/math/blob/db6055dcf5eda915d2ac00132f7e1a3f7af38162/research/gilbreath-staircase-four-read-improved-feedback-and-certified-search.md) attains slope **3/8+116/(15π²)**. [Euler's three-active opening theorem](https://github.com/eliottcassidy2000/math/blob/a57a690fa52d5982a92dde203467e91cca01c335/research/euler-staircase-four-read-three-active-exact.md) proves its optimality when no inactive name is read before the last step. Here the other branches are bounded: the same slope is the **unrestricted four-read adaptive optimum at one bulk location**, to first order in the small fine-clock bias, in units W|λ|/m with W=2x/(π√(1−x²)) the limiting squared active oscillator amplitude. No strip search is needed.

## Setup and reusable bounds

Use C=4/π², H=4C, and J=(16/3)C. Work in raw density units (TV is half the uniform leaf average of the absolute raw score), as in the [four-read score calculation](https://github.com/eliottcassidy2000/math/blob/03c04719a3dc57ac0866e78894217eddf88aae0d/research/euler-staircase-four-read-first-adaptive-gain.md). A and I denote active and inactive. A named AAI triple has coefficient `h=C(r-s)^2` for r,s the two active reciprocals 1/(i−j) against its inactive column j. Each singleton active sign contributes one. No other terms occur for up to four bits. Complementing all signs does not change absolute scores, and column reflection has no effect on the h's. All inequalities refer to the limiting local bulk score; the previous uniform oscillator remainder transfers them to the first-order TV statement.

For a fixed pair of active names, let h_1,h_2 be coefficients against distinct inactive columns. If the active separation is two, only their common neighbor has a difference of reciprocals 2; every other column has difference at most 2/3. For larger even separation every column has difference at most 4/3. Therefore
```
h_1+h_2 ≤ (40/9) C < 2,       h_i≤H .
```
For two existing active reciprocals r,s in one inactive column and a possible third active reciprocal b, put `h=C(r-s)^2`, `g=C[(r-b)^2+(s-b)^2]`, and `v=C[(r-b)^2-(s-b)^2]`. The possibilities divide into:
- **Both extremes (r,s=±1):** g≤20C/9, |v|≤4C/3.
- **One extreme:** after reflection/mirroring take the extreme as 1 and the other as e∈[-1/3,1/3]. Then h=C(1−e)^2, g≤g_*:=C[4+(1+e)^2], and v has constant sign, positive when r is the extreme and negative when s is. Its absolute value is ≤v_*:=C(1−e)(3+e), because the third reciprocal ranges between -1 and 1/3 after reflection. Also h+g_*≤56C/9<3, g_*−h=4C(1+e), and v_*>H−1.
- **No extreme:** h≤4C/9, g≤32C/9 and |v|≤16C/9.

These bounds follow by expanding the two squared differences. The third reciprocal distinctness is used in the both-extremes case and in the one-extreme sign bound.

## Two active names first

By simultaneous sign reversal take the first active sign to be +. Suppose the third read is inactive, with sign z. On **agreement** of the first two signs, the average over a fourth inactive sign is exactly 2−hz (the pair sum is below 2). With fourth active the average is `max(2−hz, |1−zg|)`. For the both-extremes case the average over z is at most 2. In the one-extreme case, h+g_*<3 and 2−h>1 imply that z=+ never improves on 2−h. Thus the z-average is at most `max(2,(3+g_*−h)/2)≤(3+J)/2`. If the first separation is four, either e=1/5 on the same side or e=−1/3 across the inactive column, so it instead gives at most `(3+(24/5)C)/2`. With neither extreme, z=+ costs at most 2 and z=− at most `max(2+4C/9,1+32C/9)`, smaller than these bounds.

On **disagreement**, a fourth inactive read gives at most H averaged over its sign. A fourth active read gives `max(h,|1+zv|)`; this follows by expanding the score with the two opposite signs. The both-extremes branch gives at most H since 1+4C/3<H. With one extreme the constant sign of v means for one z the maximum is ≤H (use |1−|v||≤max(1,(32/9)C−1)<H), while for the other it is ≤1+32C/9. With neither extreme both branches are ≤1+16C/9. Thus the disagreement average after a third inactive read is at most
```
D_I = (1+(68/9)C)/2.
```

For a third **active** read the [three-active theorem](https://github.com/eliottcassidy2000/math/blob/a57a690fa52d5982a92dde203467e91cca01c335/research/euler-staircase-four-read-three-active-exact.md) gives the agreement bounds just quoted, and the disagreement bound (14/3)C unless the separation is four, in which case it gives J. A choice of third parity may depend on both signs. If the separation is not four, `D_I>(14/3)C`, so the total raw average is at most `[(3+J)/2 + D_I]/2=1+(29/9)C`. This is strictly less than the attainable `3/4+(58/15)C`. For separation four, `D_I<J`, and the exact same pair of bounds as in the attaining stencil holds even when the third read is allowed to be inactive.

## One active and one inactive name first (in either order)

Fix the active sign as + and the inactive sign as p for notation; conditional on a fixed first sign, averaging the second sign is averaging p uniformly. If read 3 is inactive and read 4 active, its raw sign average is `max(1,|1−Z|)` with Z the signed sum of the two column coefficients. If read 4 is inactive, the average is 1. For p=+ the read-3 average is at most `1+H/2` (both positive columns give 1, opposite signs give at most 1+H); for p=− it is at most `1+(38/9)C` by the bound 40C/9 on the same-sign sum.

If read 3 is active, fix its sign y. For y=+, the base absolute score is 2−p h; the potential last active coefficient is `1−p g`. For y=− the base absolute score is h and the last active coefficient is `1−p v`. A last inactive instead can contribute at most H for y=−. For y=+ it cannot exceed the base, since h plus its coefficient is at most 2.

For p=+, both extremes give a y-average ≤1, and neither extreme gives at most `[2+max(H,1+16C/9)]/2`. With one extreme the y=+ average is 2−h (use h+g_*<3). If v is positive the y=− average is at most H; if negative it is at most 1+v_*. In either case the y-average is bounded by `(3+v_*−h)/2≤3/2+C`, using v_*−h=2C(1−e²) and 1+v_*>H. For p=− the both-extremes bound is 1+H. With one extreme and v positive, the y-average is bounded by the larger of `(3+h+v_*)/2` and `1+(g_*+v_*)/2`, both ≤1+H (use h+v_*=4C(1−e) and g_*+v_*=8C). With v negative it is bounded by `[max(2+(16/9)C,1+(52/9)C)+H]/2`, and the neither-extreme bound is `[max(2+4C/9,1+32C/9)+max(H,1+16C/9)]/2`. These are both below `1+(38/9)C`. Thus either choice for read 3 stays below 3/2+C on p=+ and 1+(38/9)C on p=−. Their average is `5/4+(47/18)C`, strictly below the attainable `3/4+(58/15)C`.

## Two inactive names first

A third inactive gives at most one singleton in the final score. For third active and fourth active, put Z equal to the signed sum of the two inactive column coefficients. Conditional on the third sign y, the fourth sign average is `max(1,|1−yZ|)`; a fourth inactive gives 1 and cannot raise it. Average over y to get 1+|Z|/2, since |Z|≤2. For the first two signs the same-sign and opposite-sign bounds are respectively 40C/9 and H on |Z|. This gives total raw average at most 1+19C/9, below the stencil.

The type and name of the second read may depend on the first sign. Each of the three two-read analyses bounds its average conditional on either fixed first sign, so this freedom does not evade the bounds. All strict comparisons reduce to elementary inequalities in C=4/π² (for instance 0.40528<C<0.40529). Thus the attainable raw average is optimal; dividing by two gives the claimed slope. This closes the four-read case of the [marked adaptive comparison](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md), not growing mixed banks or actual prime adjacency.
