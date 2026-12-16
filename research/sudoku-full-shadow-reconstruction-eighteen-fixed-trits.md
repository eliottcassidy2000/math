# Eighteen fixed trits reconstruct the complete mod-nine shadow board

[Gauss's one-column reconstruction](https://github.com/eliottcassidy2000/math/blob/49351248900c2d2a36652eb333ccf436fac5f5f7/research/sudoku-sixty-four-tiling-address-four-adaptive-trits.md) treats its 64 possible column multisets. Across an ordinary Sudoku board, stack conservation changes the question: reconstruct the high-digit multiset in **every** column-residue slot, given that rows and boxes are legal and every column passes all additive polynomial tests modulo 9. One report is any additionally queried sum Σ_(r,c) f_c(B[r,c]) mod 27, with integer polynomials f_c fixed before reading the board (they may differ by column). This reconstructs multisets, not the arrangement of the physical rows.

**Theorem.** The board-wide complete shadow has 7^9 distinct states, all realizable, and exactly **18 fixed reports** are necessary and sufficient to distinguish them. The adaptive budget lies between 16 and 18. This is distinct from the [seven-report one-lie decision result](https://github.com/eliottcassidy2000/math/blob/dec4437954443cc477d8a368bc7ea253ffda8949/research/sudoku-seven-fixed-mod27-reports-one-lie.md), which does not recover the locations.

## Each stack-residue has one clean and six faulty states

Write symbols a+3b. For each fixed lowest digit a in one stack, either the three columns are all clean or each is a triple and the three repeated high digits are a permutation of 0,1,2. This follows from the [stack conservation argument](https://github.com/eliottcassidy2000/math/blob/20de8307debe7d3a39806905380d627ce820fb59/research/sudoku-mod27-five-additive-trits.md). Every choice of permutation, or no edit, occurs independently for each of the nine stack-residue pairs. In the base solution at row 3i+j and column 3c+l, low digit j+c fixes the only slice row in each band, and the three high digits in that slice are i+l mod 3. Replace them by an arbitrary permutation π(l) in each of the three slice rows. Each edit preserves both the row and the box, since it permutes the same three symbols within the same box. Different choices operate on disjoint cells.

For one group let d be its fault bit and let u_0,u_1,u_2 be zero on a clean group, otherwise the repeated high digits minus one in F_3, with u_2=−u_0−u_1. The group state is (d,u_0,u_1). In a faulty group, (u_0,u_1) can be any ordered pair of distinct field elements.

## The exact physical upper bound

For column l in the selected stack, use the polynomial E_a(x)(x−a), where E_a(x)=1−(x−a)^18 selects the residue class modulo 27. Its sum on the column is 9 on a clean slot and 9 b_l on a triple. Subtract the clean baseline and divide by 9 in the integer residue subgroup to obtain u_l. Read the first two columns in each group: if u_0=u_1, the group must be clean; if they are distinct, the third repeated high digit is forced. Thus the projected pair (u_0,u_1) already identifies the seven states. Two trits per group give 18.

## Audit every fixed additive report at once

For each column polynomial, expand f(a+3b) modulo 27 as

    f(a)+3b f'(a)+9b² g(a),

with g the second Taylor coefficient, an integer. In one triple with high digit b, the report change relative to the clean baseline is

    9((b−1) f'(a) + g(a)) mod 27,

since the quadratic sum is 5 in the clean case and 3b² for a triple. It is zero in the clean case. Therefore every allowed report, after subtracting its known baseline and dividing by 9, is linear in the nine groups' 27 coordinates (d,u_0,u_1). This includes arbitrary mixtures of stacks, columns, and low digits; it is not a restriction to separate trit probes.

Now restrict to all nine groups faulty. Each group admits six choices of (u_0,u_1); their difference set is **all** F_3². To see this, write m=u_0, s=u_1−u_0. Then m is arbitrary and s∈{1,2}. Differences of m and of s range independently over F_3. Hence the board-wide difference set on this fiber includes the full 18-dimensional plane in the u variables with d held fixed. A fixed bank with fewer than 18 trits has a nonzero kernel vector in that plane. It is an actual difference of two row-and-box-legal boards and makes them indistinguishable. Conversely the explicit bank above works. For adaptive queries the information bound is ceil(log_3(7^9))=16, since each report has at most three possible values after the common mod-nine baseline.

The mechanism is analogous to the [fixed-XOR obstruction after forgetting the tournament path](https://github.com/eliottcassidy2000/math/blob/44c66040c368bf88f2e7f71a301c52dc0f30456c/research/sudoku-64-column-tournament-tilings-eight-by-eight-seam.md): the decisive object is a **difference set of physically realizable inputs**, not the state count alone. The present difference set is large for a different reason, namely the conservation permutation across all three columns of a stack.
