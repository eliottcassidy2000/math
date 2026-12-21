# Four sufficient statistics for a terminal tournament bank

Extend the [terminal triangle](https://github.com/eliottcassidy2000/math/blob/4cee69bcb8cf2a410c6788bb6165d62322f3fcf9/research/hadamard-chan-pak-strong-terminal-triangle-gap-repair.md): every chain vertex beats every vertex of a finite terminal tournament S. The apex a has chain word b and the nonempty proper set I of vertices of S pointing to a. Write h=H(S), g=H(S+a). For j=0,1, set L_j to the sum of H(S−V(P)) over nonempty directed paths P in S that end in I and have vertex-count parity j; count the empty residual tournament as 1. Then, with B the binary integer of b, the exact count is
```
H = 2h Q(b) + g + (L_0+L_1) B + (L_1−L_0)(B mod 2).
```
Proof: split odd-cycle packings into those with a confined to S+a or absent (weight g), those whose a-cycle meets the chain only (weight 2hQ), and mixed a-cycles. Fix the first chain vertex i. The chain continues in increasing order, then visits P, then returns to a. For i<n, half the 2^(n−i) continuations have either parity, and the cycle weight 2 cancels the half; for i=n only the odd length 1 is available. The rest of the cycle packing lives in S−V(P). This proves the four-statistic law. Distinct marked banks with the same four statistics are interchangeable in every chain length, not just for one spectrum.

## Four terminal vertices

There are exactly 26 signatures (h,g,L_0+L_1,L_1−L_0) among nontransitive labeled four-vertex S and nonempty proper I. Iterate 64 orientations and 14 masks I, discarding H(S)=1; compute H on each induced subgraph by direct path enumeration. All such banks have feedback vertex number at most two: remove a and one vertex from S to make it transitive (in each of the three nontransitive four-vertex classes there is a transitive triple). A strong S gives a strong combined tournament after stripping leading zeroes; do not assume that for the whole bank. Representatives below use orientation code z with least significant bit for pair (0,1), pairs in lex order, 1 for forward; M is the mask for I.

```
3 9 6 0 2 1
3 13 12 0 2 3
3 15 18 0 2 7
3 3 3 3 2 8
3 5 9 3 2 9
3 5 15 3 2 11
5 11 7 1 4 1
5 13 9 1 4 2
5 15 16 2 4 3
5 9 6 2 4 4
5 13 13 3 4 5
5 11 15 3 4 6
5 11 22 4 4 7
5 9 5 1 4 8
5 11 12 2 4 9
5 15 14 2 4 10
5 13 21 3 4 11
5 9 11 3 4 12
5 9 18 4 4 13
5 9 20 4 4 14
3 5 3 1 5 1
3 15 12 0 5 2
3 13 15 1 5 3
3 5 6 2 5 5
3 9 18 2 5 7
3 3 9 3 5 13
```

For the same open endpoint gap as the earlier note, with leading 1 hence B≥2^(n−1), discard widths whose interval [g+C2^(n−1)+min(0,d), g+(h+C)2^n+max(0,d)] misses the gap (C=L_0+L_1, d=L_1−L_0). Since C≥3 and d≥0 for every listed signature and both triangle choices, n>2r+2 is impossible for r≥5. Enumerate remaining B and evaluate Q by adding ceil(prefix/2) before each zero bit. Mark the interval at the odd H given by the formula. For clarity the bank column below includes the original triangle sizes too.

| r | open gap size | one-apex misses | misses after also allowing terminal size 3 or 4 |
|--:|--:|--:|--:|
|5|23|12|2|
|6|47|21|3|
|7|95|47|1|
|8|191|98|7|
|9|383|206|10|
|10|767|396|27|

At r=10 a strong S with z=4, M=7, and chain word 10011000101100000 yields 2,100,773; neither the complete one-apex chart nor the size-three terminal bank realizes this count. Overall the size-four bank fills 226 of the 253 misses left jointly at this scale by those two smaller constructions. The 27 survivors are not exclusions for arbitrary tournaments. Next: keep the same four-statistic test when extending the bank rather than recomputing long tournaments.
