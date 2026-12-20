# Where the exactly balanced dyadic seams accumulate

The [marked repeat/switch language](https://github.com/eliottcassidy2000/math/blob/e915bf231cf9c5942b243a721bf99d82848d2654/research/erdos-omission-four-label-exactly-balanced-dyadic-seams.md) gives an exact topology as well as the linear depth count. Let S consist of the nonempty exactly balanced dyadic seams, including 1. Its accumulation set in the real line is exactly
```
S' = {0,1,3/2}
     ∪ {2^(-j) : j≥1}
     ∪ {3/2−2^(-j) : j≥2}.
```
Consequently the second derived set is {0,3/2}, and the third is empty. In particular the closure is countable and has Hausdorff dimension zero. The apparent reflected balance at the interior seam is not dense even where the law has support.

Proof. At a minimal-depth seam, the common prefix is the fractional part's initial bits before the last, necessarily 1, bit. Translate each accepted language into this coordinate. For start (0,0), the form A^i B A^j B has final point
```
2^(-i-1) − 3·2^(-m),     m=i+j+4, i≥0, j≥1.
```
Indeed its run of ones occupies positions i+2 through i+j+2, followed by a zero and the terminal 1. For fixed i and j→∞ the points approach 2^(-i-1); if i→∞ the points approach 0 uniformly in j. The one-switch forms from (0,1) and (1,0) are respectively 1−3·2^(-m) and 1+3·2^(-m), m≥4. The remaining start-(1,0) form B A^i B A^j B gives
```
3/2 − 2^(-i-2) + 3·2^(-m),     m=i+j+5, i≥0, j≥1.
```
For fixed i it approaches 3/2−2^(-i-2); if i→∞ it approaches 3/2 uniformly in j. These lists exhaust all unbounded-depth subsequences: choose one family on a subsequence, then in a two-index family either the first index grows or a fixed first index recurs. Conversely each listed limit occurs. The two infinite arrays of limit points themselves accumulate only at 0 and 3/2. This concerns the reference omission-host deficit, not the unrestricted Erdős problems.
