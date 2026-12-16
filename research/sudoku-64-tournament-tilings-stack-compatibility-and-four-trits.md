# The two sets of 64: a marked tournament chart, an exact Sudoku gluing law, and four adaptive trits

**Exact.** The 64 mod-9 column multisets are in bijection with the 64 fixed-spine order-five tilings, viewed as an 8×8 binary address board. Single-column coordinates transfer, but the cube's arc-flip edges are not Sudoku's gluing relation. Stack compatibility gives a different matrix with integral elementary factors 1, 2, 4 and 8. To identify the full column multiset after the mod-9 tests, exactly four adaptive or six fixed additive mod-27 reports are needed.

## 1. The two axes and what the marking buys

Fix the tournament spine 0→1→2→3→4. Its old order-four tiling has free arcs (0,2),(0,3),(1,3); appending site 4 has free arcs (0,4),(1,4),(2,4). Use the former three bits as row and the latter three as column. This is an actual decomposition by erasing the last spine site, not a count of 64 unlabeled tournaments. Match the free arcs in those listed orders.

For a Sudoku symbol a+3t, the integer-polynomial mod-9 shadow has four states independently at each a: clean (one of each t), or a triple of t=0,1,2. Mark these 00,10,01,11 respectively; in row i and column j of the 8×8 board, the a-th pair consists of bit a of i and bit a of j. This comparison preserves the marked two-axis address and clean test, which is the OR of the two bits at each position. It cannot make all three nonzero labels into one-arc neighbors of clean, and no binary-square edge model can contain all permutations of the three defective labels fixing clean: the square has only two neighbors of clean. These distinctions matter before forgetting the tournament spine.

## 2. Compose by matching the physical stack

At any given residue a, across the three columns of one stack, three legal boxes imply high-digit counts (3,3,3). A triple contributes (2,−1,−1) up to permutation relative to clean. Therefore the three paired-bit states must be all zero or all three distinct nonzero values. Given the first two columns x,y in (F₂²)³, there is an exact, component-by-component test:
- (x_a,y_a)=(0,0), or the 2×2 binary matrix with columns x_a,y_a has determinant 1;
- the third column is then x⊕y.

XOR closure alone is insufficient: (0,v,v), with v≠0, passes XOR but fails actual multiplicity conservation. It is the same reason the marked matrix-halves atlas uses a named middle index rather than just a projected tensor product. There are precisely 7³=343 ordered compatible first pairs, not 64², and 2^s partners for a column with s defective residue classes.

All compatible assignments across all stacks occur on actual row-and-box-valid boards. Extend the starting board of the five-trit note: write r=3i+j, c=3k+l and B[r,c]=(j+k mod 3)+3(i+l mod 3). Independently for each (k,a), leave it unchanged for a clean stack-residue, or, for any of the six permutations σ of {0,1,2}, replace the high digit by σ(l) in the three rows j=a−k mod 3 of stack k. Every local modification only permutes the three symbols in one box and row at a time. This proves sufficiency and gives exactly 7⁹ distinct realizable profiles of *ordered column multisets* across the board, not a count of cell-level boards.

Writing H=diag(1,J₃−I₃), the compatibility matrix on the 64 addresses is H⊗H⊗H. Over F₂ its rank is 27; over Q its rank is 64. Indeed H has Smith diagonal (1,1,1,2) (the triangle block has a unit 2×2 minor and determinant 2), and tensoring the unimodular generators gives elementary factors 2ʲ with multiplicity binom(3,j)·3^(3−j). Integer matrix powers count genuine chains: at each active slot the r-step endpoint entry on the triangle is (2^r−(−1)^r)/3+(−1)^r·1_{u=v}; inactive slots stay inactive. Thus an active partner contrast after normalizing each step has multiplier −1/2, the same one-triangle mechanism as the old named-pair clock, not evidence that Sudoku and the larger tournament walks coincide.

## 3. Raw polynomial reports: four with feedback, six fixed

Fix the selected column and use E_a(x)=1−(x−a)^18, the class indicator modulo 27. In each a the two linear trits of interest are
    d_a = (Σ E_a(x)(x−a)^2 − 18)/9 mod 3,
    u_a = (Σ E_a(x)(x−a) − 9)/9 mod 3,
where division uses the difference residue modulo 27. These give S={(0,0),(1,0),(1,1),(1,2)}: the clean pair is zero, and a triple has payload t−1 mod 3. Because f(a+3t) expands modulo 27 through degree two in t, every possible additive polynomial report, after subtracting the clean baseline and dividing by 9, is a linear form on (d_0,u_0,d_1,u_1,d_2,u_2). Conversely the displayed polynomials realize every such form. Restrict attention to queries on this column alone. Every S³ state occurs physically by §2.

For fixed reports, S−S=F₃², so (S³)−(S³)=F₃⁶. Any nonzero kernel produces a collision. Six fixed reports suffice by reading the coordinates. With feedback, three trits have only 27 leaves, so four are necessary. The following three-query prefix leaves at most three states, which can be separated with one more linear form. The coefficients named below refer to the six-coordinate order just given.

1. Read i=u₀+u₁.
2. If i=0 read j=d₀+u₀−d₁; otherwise read j=u₀.
3. At (i,j), use the indicated form (columns j=0,1,2):
       i=0: d₀+u₂       u₀+u₂       d₀+u₂
       i=1: d₀+u₂       u₁+u₂       d₂
       i=2: d₀+u₂       d₂          u₁+u₂
   The maximum remaining size is three: direct substitution of the four values per slot gives sizes (3,3,2) at every (i,j) except (1,2),(2,1), where sizes are (1,3,0) by third reply.
4. Pick a linear form nonzero on each pairwise difference among the remaining candidates. At most three proper hyperplanes are forbidden and they all contain zero; their union contains at most 1+3(3⁵−1)<3⁶ vectors. Use the reply to identify the last candidate.

This recovers all six address bits, not just the yes/no clean flag. The result concerns these column-only modular reports, not the runtime or correctness of the asymptotic Sudoku solver, which keeps exact integer payloads. It does not transfer to Collatz first hits without an actual conservation identity and independently realizable orbit witnesses.

Prior sources: [fixed-spine cube and deletion](https://github.com/eliottcassidy2000/math/commit/49c09a98223e34274191df9758aa2d920aafa09e), [older 64-tiling address audit](https://github.com/eliottcassidy2000/math/commit/b32ee164e84de0cced70fe19fc5efaaa4fd9eaaa), [marked matrix-halves atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-binary-matrix-halves), [mod-9 column law](https://github.com/eliottcassidy2000/math/commit/32c2eb476541351f55404b50e60e895b71703734), [five-trit board validity test](https://github.com/eliottcassidy2000/math/commit/20de8307debe7d3a39806905380d627ce820fb59), and [original solver](https://github.com/archie-mckenzie/subexponential-sudoku).
