# A sharp one-erasure decoder for the split ternary terminal group

Start from [Gauss's terminal composition ledger](https://github.com/eliottcassidy2000/math/blob/e5627ff6c7ff6d584a73dd8a56da903ba17a279a/research/gauss-split-ternary-all-heights-six-phase-exact-completion.md#the-terminal-composition-factors-recover-the-entire-initial-height) in the split (p,e)=(3,1) family, and use [Cauchy's binary character formula](https://github.com/eliottcassidy2000/math/blob/418d3a039b69ada02caf5bd059d3ad5331170bb8/research/cauchy-split-ternary-terminal-character-count-closed-law.md). Remove the known fixed companion first. A read records multiset multiplicities of the remaining nonabelian simple factors, but may omit one occurrence. No false types, arbitrary replacements, or errors in the fixed companion are allowed.

**Exact ambiguity.** Each ambiguous read comes from exactly two heights, an odd T and its even successor T+1. In each such pair there is exactly one ambiguous read: delete one GL_d(2) from the odd ledger or one GL_(d+1)(2) from the even ledger, where d is the last square dimension of the odd branch. For T=1 take d=3. The parity of the initial height repairs every ambiguity. If instead one uses the rank of the terminal binary abelianization, the only residual ambiguous pairs have smaller height T=1, T=5, or T≥9 with T≡3 mod 6.

## One transported label

Let M_T denote the exact nonabelian multiset and e_d denote a copy of GL_d(2). We have

    |M_T| = 2 ceil(T/2),
    M_(T+1) − M_T = e_(d+1) − e_d  for odd T.

The first identity holds because each rectangle launch adds two nonabelian composition factors, even when a whole-factor swap subsequently changes the abelianization. The odd terminal additionally has a square with two equal nonabelian factors. For the second identity, compare the odd-to-even transitions inside the six-phase ledger: (3,1)→(2,2) or (4,2)→(3,3) directly replaces one GL_b(2) by GL_(b+1)(2). On crossing into the next band the last square has dimension b+1. The odd terminal adds 2e_(b+1), while its even successor adds the next rectangle e_(b+1)+e_(b+2) beside the same preceding rectangles. The case T=1 compares 2e_3 with e_3+e_4.

Since exact size is even, parity of the received size identifies whether an erasure occurred. The size then determines the candidate two-element height pair. With no erasure the two ledgers are distinct. With one erasure the two ledgers differ by just the unit replacement above, so their coordinatewise minimum is exactly their only shared one-erasure read. This proves both uniqueness outside the listed cases and sharpness. A parity bit resolves them, and every deterministic choice of a decoder without side information fails on at least one endpoint of each pair. Finally, Cauchy's rank formula gives equality of the two ranks at T=1,5, and in the large-odd phase T≡3 mod 6 only (T=3 has ranks 3 and 4). This adds a quantitative failure mode to the composition-only observer; it does not imply ordinary Aut performs a marked read or that the timer implements a conditional instruction.

## Even the two coarse side channels together can fail

Recording the first-complete rung in addition to the binary character rank still leaves the one-erasure read ambiguous for every pair (6q+3,6q+4), q≥1. Both stop at 6q+8 and have binary rank q+4. The smaller seed gets its extra character from the square's tensor flip, the larger from swapping two whole rectangles; the character *counts* agree although their origins differ. There are two early exceptions to the large-height pattern: the rank ties at (1,2) and (5,6) also have equal stopping times (respectively 5 and 9), so they are the two additional early ambiguities. More precisely, the full list with both side channels is exactly the list with the rank side channel alone. This is a distinction between retaining the character map and retaining just the dimension of its target.
