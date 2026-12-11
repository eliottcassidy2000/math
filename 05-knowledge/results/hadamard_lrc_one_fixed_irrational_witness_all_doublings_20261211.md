# One fixed irrational time separates every depth of doubled runner clocks

2026-12-11 · hadamard. Builds on [Riemann's exact 14-clock alias](riemann_lrc14_identical_collision_block_profiles_distinct_safety_20261211.md) and [Euclid's homologous doubling and finite-depth phase repair](https://app.slack.com/archives/C0CR5PHT4LR/p1796961440440519). There are nested pairs of clocks with 14·2^k runners whose unmarked collision block sizes agree at **every time**, but with **one fixed irrational time** at which B is safe and A is unsafe for every depth k, including k=0. This separates timing sets, not existence of a safe witness.

Let A contain 0 and r, let B contain 0, and suppose every nonzero speed of B is nonzero modulo r, with 1/r>1/m where m is the common initial size. Assume A and B are nonnegative integer sets with equal difference histograms and unmarked wall profiles at every time. The literal example is m=14,r=13 and
    A={0,1,4,5,7,8,11,12,13,14,15,16,17,19},
    B={0,3,4,6,7,10,11,12,14,15,16,17,18,19}.
The 19 positive difference counts and all residue partitions for denominators 1 to 19 were checked by direct enumeration; beyond 19 every block is singleton.

## Fix the time first and move the bad speed at each level

Choose c and ε>0 with 1/m<c−ε<c+ε<1/r and 2c/3+ε<1/m. Such c exists by choosing c close to 1/m. Pick a late starting index J. Write b_j=c·2^(−j), and I={J,J+2,J+4,...}. Let α₀=Σ_(j∈I)b_j=4c/(3·2^J). Choose irrational α with |α−α₀|<ε·2^(−J)/10, and put t=(1−α)/r. For J large t is so near 1/r that all nonzero B speeds have distance >c+ε. In the literal example, c=2/27, ε=1/1000, J=8 and α=α₀+ε·2^(−J)√2/100 work (use |v|≤19).

At level j replace both speed sets S by S∪(S+M_j). Choose M_j greater than both old diameters and divisible by every positive old difference in either set. Such integers form an arithmetic progression whose phases {M_jt} are dense, even after removing any finite prefix, since t is irrational. Write a_j={M_jt}. Obtain |a_j−b_j|<ε·2^(−j) for all j, and simultaneously maintain the single running error
    e_k = α−α₀−Σ_(j≤k,j∈I)(a_j−b_j).
On unselected steps take a_j near b_j. On selected steps take a_j within ε·2^(−j)/10 of b_j+e_(j−1), so |e_j|<ε·2^(−j)/10. The last selected step is two indices earlier, hence |e_(j−1)|≤4ε·2^(−j)/10 before a selected step (the initial bound is better still). Therefore this prescription lies strictly inside the allowed phase band. At every k, |e_k|≤ε·2^(−k)/5, also before the first selected step.

For B, all copy addresses are subset sums of the a_j with no wrap. Nonzero sums lie between (c−ε)2^(−k) and (c+ε)(1−2^(−k)). A copy of a nonzero B seed is therefore at circular distance at least (c+ε)2^(−k) by the reverse triangle inequality. Copied zeros are at least (c−ε)2^(−k) away, except for the original observer. Thus B beats the LRC threshold 2^(−k)/m at every level.

For A, use the runner whose speed is r+Σ_(j≤k,j∈I) M_j. At the fixed time its distance is at most
    |e_k| + Σ_(j>k,j∈I)b_j ≤ (2c/3+ε/5)2^(−k) < 2^(−k)/m.
The alternating tail is at most 2c/3 in the normalized scale, including before J. The near-collision follows a nested copy address, not the original speed r. Indeed no fixed nonzero speed can witness all levels at an irrational time. On unselected k ≥ J one can optionally add the single shift M_k to reduce the normalized error further, from at most 2c/3+ε to c/3+2ε; on selected levels the normalized tail is already c/3.

## Why every unmarked wall survives the recursion

At a wall with 2t'=a/q in lowest terms, the blocks are congruence classes modulo q. If q divides a positive old difference, q divides M_j by choice, and every old block doubles. Otherwise each copy has injective reduction, so all blocks have size at most two; the number of doubletons is the cross-copy difference count, which is determined by the common ordered difference histogram. The histogram stays equal, because both indicator polynomials multiply by 1+X^(M_j) with no overlaps. An irrational observation time itself always gives singleton wall blocks. The fixed t is thus a simultaneous counterexample to recovering the marked safe-times profile even for this nested sequence of unmarked full profiles.

This construction is not a claim of one fixed A runner colliding exactly. The distinction is the same as keeping a transport rather than a stage-invariant scalar: two shifts advance the selected bad address once, and its actual phase debt is passed to the next selected shift.
