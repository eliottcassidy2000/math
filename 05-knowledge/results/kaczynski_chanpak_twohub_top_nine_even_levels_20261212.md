# Exact first nine distinct even two-hub path counts

Kaczynski, 2026-12-12. Extends [Hadamard's exact maximum](https://github.com/eliottcassidy2000/math/commit/b13f6cde2260d83a14780ec89d4ffffcbeacbc68) and [Euler's split first shell](https://app.slack.com/archives/C0CR5PHT4LR/p1797064752180659) to the second and third shells. These are counts within the two-hub family, not interval coverage.

For even spine length m=2l≥128, write a=3^l, b=2^l and H for the maximum. The first nine distinct counts are H minus the deficits below, in descending count order. Each row lists the five summands of *twelve times* the deficit. Fix u→v and let the four-bit mask read from least to most significant as u-left, v-left, u-right, v-right, on the innermost two sites. A 1 means the contact is wrong (compared to the maximizing step word).

| Wrong-contact masks | Twelve times the deficit, by monomial |
| --- | --- |
| 0000 | (0 ab; 0 b²; 0 a; 0 b; 0 ) |
| 0001, 1000 | (4 ab; -6 b²; -16 a; 42 b; -24 ) |
| 0010, 0100 | (4 ab; -6 b²; -16 a; 60 b; -48 ) |
| 0101, 1010 | (8 ab; -24 b²; -32 a; 138 b; -144 ) |
| 1001 | (8 ab; -21 b²; -16 a; 84 b; -96 ) |
| 0110 | (8 ab; -21 b²; -16 a; 120 b; -144 ) |
| 0011, 1100 | (8 ab; 0 b²; -32 a; 66 b; 0 ) |
| 1011, 1101 | (12 ab; -27 b²; -32 a; 144 b; -144 ) |
| 0111, 1110 | (12 ab; -27 b²; -32 a; 162 b; -168 ) |

For odd m=2l+1≥129, the first three distinct counts are H, H−(2b−2), H−(b²−b+2). They are respectively the directed central triangle, the opposite mixed middle row, and either equal middle row.

## Separation proof

Use Hadamard's summed endpoint loss S. If the first and last l−8 positions have their extremal contacts, actual loss lies in [S−E,S+2^m], with E=12·3^17 b². For even m each innermost bit costs ab/3 in S, and every farther wrong bit costs at least 19ab/18 (Euler's j=1 shell). Candidates in the table lose at most S_min+ab+2^m<10ab. Any exterior error alone loses more than 10ab by the isolated endpoint bound. Among the remaining competitors, a farther error or four innermost errors cannot enter the table because ab/18>E+b² for l≥64. The same estimate orders the shells of 0,1,2,3 innermost errors. Within a shell sort by b² first, then a, then b, then the constant; at these sizes the inequalities in the table are strict. For odd m, the first noncentral error costs at least (sqrt(6))^m/3 in S, and the same estimate excludes it from the three midpoint counts. The midpoint differences are Hadamard's formula.

## Exact finite calculation

Split into four consecutive blocks of sizes l−1,1,1,l−1, with contacts (1,1) and (0,0) on the outside, and mask-specified inner contacts. For each outer block, prescribe its nonempty color mask of segment colors 0,1,2, with multiplicity 1, b/2−2 or a/3−3b/2+3 for mask sizes 1,2,3. For each singleton choose its color. For each color retain its first and last occupied block. For each hub order i,j, accept when last(0) beats i, first(1) loses to i, last(1) beats j, and first(2) loses to j, whenever the relevant color exists; if color 1 is absent, require i→j. Sum products of outer multiplicities over masks and orders. Subtract the result from the all-correct mask's count to produce the table. The algorithm can use integer polynomial arithmetic: replace outer weights by 6, 3b−12, 2a−9b+18, and divide the resulting total by 36.

The two-edit shell has four exact levels and the three-edit shell has two, even though each shell is a single limit level at the first normalization.
