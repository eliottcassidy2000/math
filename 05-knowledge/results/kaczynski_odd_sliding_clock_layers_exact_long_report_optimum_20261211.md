# Odd sliding clock layers: exact long-report optimum and a complete census automaton

2026-12-11. Completes the odd-window counterpart to [Shannon's even pairing rigidity](shannon_sliding_clock_layers_exact_optimum_reach_and_pairing_census_20261211.md). The optimum is not periodic pairing, but there is a simple finite census and a sharp periodic extremizer for the number of long omissions.

Let m=2k−1≥5, D=m−2, N≥m, and take all m-consecutive layers as before. At optimal total report count, the missing graph has k monotone paths. There are L=N−m+1 possible starts of missing/kept reports of maximum span m−1. Put d=m−2 and write L=qd+r with 0≤r<d. The greatest possible number of **omitted** long reports among optimum banks is exactly

    q(k−1) + 1_(r>0) [floor(r/2)+1].

Thus subtract this expression from L to get the fewest long reports that must remain. The limiting long-omission proportion is (k−1)/(2k−3), strictly above the even-window one-half. This is compatible with the lower total report count and doesn't remove the short-reach penalty.

## Bound every short run of long starts

Color each rank by its missing path. A full window contains each of the k colors, with exactly one singleton and k−1 paired colors. Call i a long start if its next occurrence on its path is i+m−1. Consider any interval of at most m−2 potential starts; if necessary shift its left endpoint right to its first long start and extend right to preserve the length, ignoring positions beyond the last possible long start. Thus analyze an interval of r'≤m−2 starts beginning at a long start i. In the full window beginning at i the first color already has its pair at i+m−1. Every other long start in the short interval has its next same-color point **outside** that full window. It must either be the unique singleton in that window or have its preceding partner between i+1 and itself (strictly before itself). That preceding partner cannot be a long start in the short interval, since its outgoing omission would then end too far away, and two such later starts cannot use the same partner. If the interval contains K long starts, therefore

    K−1 ≤ (r'−K)+1,   so K≤floor(r'/2)+1.

For r'=m−2=2k−3 this is k−1. Partition the L positions into such blocks and a final remainder to obtain the upper bound.

## Attain all finite lengths

Start with the full m-window whose first and last sites share color A, whose second site is singleton B, and whose remaining sites are paired consecutively in k−2 distinct other colors. In one slide, append B instead of repeating the departing A, then on the next m−3 slides always append the departing color. Each window still has the correct counts. After these m−2 slides its pairing pattern is the initial one up to a color permutation: if the starting word is A B C C … Z Z A, it becomes Z A B B C C … Z. The rule can therefore repeat indefinitely. The first long start is present in the initial window; in each batch of m−2 newly appended sites the long-omission indicators are 1,0,1,0,…,1. Hence the indicators of long *starts* are periodic with length m−2 and pattern 1,1,0,1,0,…,1,0. Every prefix attains the displayed bound. The construction never connects across a forbidden gap: the appended color always has one existing occurrence still inside the next window and at distance at most m−1, which is its preceding path point. Truncate at any N.

## The full odd optimum census as a fixed transfer

A state is a perfect pairing of m−1 positions of a window with one singleton. There are m!! states. If the departing position 1 is the singleton, it has no legal successor: repeating its color would omit across gap m, and not repeating it would leave a missing color in the next window. Otherwise let j be its partner and s the singleton. There are exactly two moves, after deleting position 1 and shifting the window: pair the appended site with j−1 and keep the old singleton (repeat), or pair it with s−1 and make j−1 singleton (swap). Both are legal and uniquely identify their new missing edge. Conversely every optimum follows these moves because no full window can omit a color and no color can occur three times. The initial state and move word determine the missing pairs without color labels, and vice versa.

Start every state once, apply this finite transfer N−m times and sum. This is the exact number of odd-window optimal banks. A formal generating function is therefore rational for every fixed m. The transfer can also mark every long omission by multiplying a repeat edge by z when j=2, a swap edge by z when s=2, and the initial state by z when it pairs 1 with m. This gives the full finite long-report distribution, with the maximal exponent just proved. The counts for m=5 and N=5,6,7,8,9,10 are 15,24,36,52,76,116; for m=7 they begin 105,180,300,492,804,1324. These counts illustrate the absence of even-period rigidity, not a claim about the infinite Rule 30 age.
