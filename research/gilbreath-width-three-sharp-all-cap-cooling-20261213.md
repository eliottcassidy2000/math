# The sharp cooling budget at width three for all caps

Use the [cap-erasure front](https://github.com/eliottcassidy2000/abstract-structures/commit/40bb888fd62369cfde8b48ff91172050f8d1104d/abstract-concepts/gilbreath-binary-one-cap-erasure-front.md) and [Shannon's exact width-two proof and width-three data](https://github.com/eliottcassidy2000/math/commit/48e7ab57c2d4e3fdaa0a418400bc4c0e658b0ca4). For three integer columns of height ≤H driven from the right by arbitrary binary inputs, the sharp number of boundary ones forcing all three columns into {0,1} is **2H−1 for every H≥4**. At H=2,3 the previously proved values are 3,6. Zeros may occur anywhere.

Write the strip from near to far as a,b,c. Each tick replaces it by (|a−y|,|b−a|,|c−b|), where y is the boundary bit.

## Stage I: a is already binary

If the cap is M≥2, the sufficient number of subsequent ones is 2M−1 if a starts at 0, and 2M−2 if a starts at 1. To prove this when b is already binary, use the marked identity y_t=b_t XOR b_(t+2). Up to but not including time T, its number of ones is at most
```
2 sum_(t<T) b_t + b_T+b_(T+1) − b_0−b_1.
```
The extra value b_(T+1) depends on the known intermediate column and is binary (can also extend the boundary by zeros). If c is still hot, c has never entered the absorbing binary band, so the sum is at most M−2. Also b_0+b_1≥a_0. Survival therefore requires at most 2M−2−a_0 ones.

If b starts at B≥2, it becomes 1 after B−1 ticks with a=1. Until and including that exit tick (whose pre-tick a equals 1), the number of boundary ones is at most 2(B−1)−a_0: count changes of a; if a ends at 1 the last transition is 1→1, improving the elementary count by at least one. If c ever folds with b>c in this stage, just afterward c≤b+1 in the updated columns (b drops by at most one per tick). This inequality persists until b reaches 1: |c−b|≤b for b≥2 when c≤b+1. Thus c≤2 at exit and the next tick cools c. If there was no such fold, c paid at least B+(B−1)+…+2, counting the ticks with a=1 only. At exit, if c is still hot, its lower cap M'≤M−[B+(B−1)+…+2] can be used in the already-binary-prefix case. Since the amount paid is ≥B, the combined bound is no larger than 2M−1−a_0. If a or b is already binary at an earlier time it stays so as long as the right driver is binary; this justifies the survival and exit tests.

## Stage II: a starts hot

Let a_0=A≥2. It first reaches 1 after A−1 boundary ones, at which point Stage I gets the improved phase a=1. Let w=floor((A−1)/2). We claim b,c are then capped at H−w. For A=2 this is vacuous. For A≥3 there are two successive warmup ticks with pre-tick a in [w,H−w]: if w=1, start when a=3, which is allowed because H≥4; if w≥2, start when a=w+1. The subsequent pre-tick value drops by at most one and is still hot. The two-fold estimate below proves the cap claim at the end of those ticks, and all subsequent folds during the warmup keep the cap because a only declines.

Indeed, at the first of those ticks b'=|b−a|≤H−w and c'=|c−b|. If c'≤H−w, the second c fold is done. Otherwise if c−b>H−w, then b<w≤a; the second c becomes |c−a|≤H−w (since c is near H and a is in the interior). In the other case b−c>H−w, then b>H−w≥a and c<w; the second c becomes |a−c|≤H−w. The second b is also capped because b' and its driver are both in [0,H−w]. This is a quantitative interior fold: two ticks lower the far height cap without assuming the folds' signs are independent.

The total budget is now at most (A−1)+(2(H−w)−2)≤2H−1. For sharpness, from (0,0,H) prescribe a binary middle column as follows: choose the binary middle trace b to start with a long block of zeros punctuated by ones separated by at least four ticks, and prescribe y=b_t XOR b_(t+2). For H−2 isolated ones in b at times 2,6,…,4(H−2)−2, read up to time T=4(H−2)+2, and put a final next middle one at time T, plus one at time T+1. Before T the middle has discharged H−2 times only, leaving c=2; each interior impulse contributes precisely two distinct boundary ones, and the two marks at T,T+1 contribute one each. The prefix therefore survives 2(H−2)+2=2H−2 ones. Initial a=b_0 XOR b_1=0. This establishes sharpness.
