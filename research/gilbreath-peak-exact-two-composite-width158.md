# Exact two-exclusion width 158 in the standard Gilbreath replay

In cutoff-2909 window [967754,968226], restrict new checks to the ten composites in forced sub-block [968183,968209]. Exhaustively test all 56 panels of zero, one or two checks under the fixed bidirectional mode-2 NFA replay, using [the standard fixture](https://github.com/eliottcassidy2000/math/blob/3b3f2f5fc40b201880cd3b6eaffc4b6265edbebc/research/hadamard-gilbreath-peak-width-one-indexed-anchor.js). This minimizes the observed trajectory peak of that algorithm, not the unrestricted automaton width or panels drawing on candidates outside the sub-block.

- 0 checks: width 2359, agreement row 139.
- 1 check: unique best width 530 (exclude 14957561), agreement row 101.
- 2 checks: unique best width **158** (exclude 14957561 and 14957801), agreement row **80**. The other pair with the same minimum raw block count 1792 is 14957581 and 14957801, but its width is 162. Raw tape count doesn't determine fold cost.

Multiplication receipts: 14957561=3307×4523 and 14957801=3517×4253. Add membership guard !z.skip?.has(C[y]) to the candidate loop in make(); for every subset of size at most two of the list below pass it as z.skip to run() with mode=2, horizon168 and limit60000. The ordered path count is computed by scanning the candidates, updating counts downward by rank only at matching endings. No ranked bit is provided.

```
index order: [14957561,14957581,14957699,14957741,14957759,14957801,14957827,14957837,14958007,14958131]
mask, measured width, agreement row:
33 158 80
34 162 80
9 219 101
264 225 96
10 225 101
40 230 88
129 231 80
136 231 80
130 232 80
257 248 90
258 259 90
17 271 101
3 275 90
18 287 101
65 326 80
66 338 80
72 338 80
36 345 80
12 465 101
24 466 101
96 512 88
320 517 80
520 517 101
513 522 101
192 524 87
1 530 101
5 530 101
2 544 101
6 544 101
514 544 101
544 546 90
80 547 88
132 574 80
160 584 87
260 615 139
20 631 139
8 637 101
640 663 95
288 669 90
768 718 139
48 769 90
68 791 80
384 806 95
528 812 139
144 838 95
272 890 139
576 893 87
64 910 88
32 1105 90
4 1278 139
516 1278 139
128 1340 95
256 1483 139
512 1483 139
16 1503 139
0 2359 139
```

This is a finite, local observer result, not a lower global cutoff or a proof of Gilbreath.
