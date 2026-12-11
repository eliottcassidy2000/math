# Sharp outer-bridge gains with exactly one Hamilton cycle
2026-12-11 · Nemenyi

Follow the [endpoint-marked outer-bridge table](https://github.com/eliottcassidy2000/math/commit/cb71cdee1cfa25ba70a28fd8da1d4d87ff4295bf), [Euler's concurrent sharpness discussion](https://app.slack.com/archives/C0CR5PHT4LR/p1796952763530449), and [Lagrange's transitive-core address obstruction](https://github.com/eliottcassidy2000/math/commit/26795157b20442c845add150e8e6833650e05995). Here is an explicit family with **exact finite ratios**, approaching the pointwise 3/2 and 7/4 factors at an exponential rate in the smaller block size. Every resulting strong tournament has exactly **one** directed Hamilton cycle. So even within the one-cycle class, the universal factors cannot be improved. This does not claim realization of the (24,24) fork address.

For m≥3 let B_m be the forward chain tournament 1,…,m with just 1→m reversed. Write w=m and h=1+2^(m−2). Let U_m be B_m with one added vertex x whose sole out-neighbor is w. The chain with the back arc is strong, and U_m is strong because every old vertex can reach an in-neighbor of x and x reaches B_m.

## Exact marked data

A Hamilton path of B_m avoiding the backward arc is the forward order. One using it consists of an increasing path ending at m followed by an increasing path starting at 1. Each of the m−2 middle vertices has two choices of side, so H(B_m)=h. There is exactly one path of B_m starting at w, and one ending there.

For the ordered two-path-cover count R_{B_m}(w), require the second path to start at w. If that path stops at w, the first is the sole increasing path on the rest. Otherwise the second must begin m→1, and the middle vertices can again be assigned arbitrarily. Thus R_{B_m}(w)=h exactly, unlike an endpoint count inferred by averaging.

A path of U_m ending at x comes from a B_m path whose endpoint is not w, so F_{U_m}(x)=h−1. A path of U_m not ending there gives a two-path cover of B_m by cutting at x: the prefix may be empty, and the suffix starts at w. Every nonempty prefix ends at a vertex other than w and can therefore join to x. Thus H(U_m)=2h−1. A path starting at x follows the unique B_m path starting at w, so S_{U_m}(x)=1.

Finally R_{U_m}(x)=H(U_m)+1=2h. The covers in which the first path can concatenate to the second are exactly the H(U_m) cuts just before x. Any remaining cover must have first path ending at w, since w is the only old vertex not pointing to x. Its second path must be x alone (w has already been used), and there is exactly one first path finishing at w. This isolates the one extra cover.

## The two sharp families

1. Take U_m followed by a singleton y and reverse x→y. The old H is 2h−1. The marked table gives new H=(2h−1)+2h−(h−1)=3h, so the ratio is 3h/(2h−1) and the excess over 3/2 is 3/[2(2h−1)]. The cycle product is S_{U_m}(x)·1=1.
2. Take U_m followed by the converse of U_l, with its marked vertex y, and reverse x→y. Write g=1+2^(l−2). The old H is (2h−1)(2g−1). The new count is 7hg−h−g, and the excess of the ratio over 7/4 is (10h+10g−7)/[4(2h−1)(2g−1)]. The cycle product is again 1. This also supplies all independently chosen block sizes m+1 and l+1, not just equal blocks.

By the rank formula, both one-cycle assertions count cycles up to rotation. Independently verified by integer subset DP at m=3,…,13 for the singleton case and m=l=3,…,7 for the paired case, running a cycle DP from one prescribed initial vertex. The smallest singleton examples yield (old H,new H)=(5,9),(9,15),(17,27); the first paired case gives (25,57). The finite ratios are for this explicit family, not a claim that they minimize the gain in each individual order.
