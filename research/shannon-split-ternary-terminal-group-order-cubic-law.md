# Split ternary clocks: exact terminal group and strictly increasing terminal size

The [all-height six-phase law](nemenyi-split-ternary-all-height-first-complete-law.md) and [independent induction](erdos-split-ternary-six-rung-cycle-all-heights.md) give the first complete rung. The feedback clock also gives a closed **terminal group**, even on heights that finish earlier than their predecessor.

Put F_b=Aut B(b+1,b) (rectangular complete tensor group), W_b=F_b wr C₂ (two leaves), and S_b=complete successor of the square B(b,b). Here b≥3; for b=3 use the exceptional nonsplit cocycle successor, which is perfect; for b≥4 S_b is the square tensor with its axis flip. J is the fixed original complete companion. These groups and their character ranks have been established in [Hardy's proof](hardy-split-ternary-central-bank-step-and-first-ten-complete-rungs.md). For T≥2 write T−2=6q+j, with 0≤j<6, and b=3+q. Define
```
C_q = J × ∏_(k=3)^(b−1) (W_k × F_k).
```
Then the complete terminal group is exactly C_q times the following factors:
```
j=0: F_b
j=1: F_b × S_b
j=2: W_b
j=3: W_b × S_b
j=4: W_b × F_b
j=5: W_b × F_b × S_(b+1).
```
For T=1 the terminal group is J×S_3. The first completion time is 5,5,7,8,9 for T=1,…,5, and for T≥6 equals T+(3,5,3,5,4,5)[T mod 6].

Proof of terminal table: at rung 3+6q the live state, apart from C_q and the declining odd rail, is E_(b+1). The next five live states are B(b+1,b) E₁, F_b E_(b+1), F_b B(b+1,b) E₁, F_b² E_(b+1), W_b B(b+1,b) E₁. The sixth gives W_b F_b E_(b+2), since the swap at offset five contributes one new binary character. The first absence of the odd rail is rung T+1 and hence has offset j. At j=0,2,4 the final E_(b+1) becomes a rectangle; at j=2 the pair of equal rectangles needs its delayed swap. At j=1,3,5 the E₁ first becomes E_b (or E_(b+1) at j=5), without the extra odd-side bit; it then forms a square. The pending rectangular factor finishes first, and any equal pair swaps independently before the square finishes. This gives precisely the six products above. For T=2 the initial center already has rank four, with the same j=0 result. For T=1 the exceptional rank-three start is S_3. No new equality of types is possible, since each rectangular type has different GL simple-factor lists and each square has two identical axes. Whole-factor wreath groups have a doubled rectangular perfect residual, distinguished from all square and individual rectangle residuals. The exact separation arguments are those in Hardy's source. Accordingly these are full ordinary groups.

## Increasing order and the cubic size law

For b≥4 put g_b=|GL_b(2)|, so
```
|F_b|=2^(b(b+1)) g_(b+1) g_b,  |W_b|=2 |F_b|²,
|S_b|=2^(b²+1) g_b².
```
The first formula also holds at b=3, while |S_3|=2^12 g_3² because its translation module is 4×3 with no flip. In all cases 1<|S_b|<|F_b|: for b≥4 the quotient is |F_b|/|S_b|=2^(b−1)g_(b+1)/g_b>1, and for b=3 it is g_4/g_3>1. These strict inequalities compare every adjacent pair in the terminal table, including j=5→next j=0 where C expands by W_b F_b and the only comparison left is S_(b+1)<F_(b+1). Thus the **terminal group order is strictly increasing in T**, even though the first-complete time decreases at two residues mod six. Distinct heights have distinct terminal groups.

Using log₂ g_b=b²+O(1) gives log₂|F_b|=3b²+3b+O(1) and log₂|W_b F_b|=9b²+9b+O(1). Summing over b=3,…,q+2 and noting the remaining bounded number of factors contribute O(q²) proves the asymptotic
```
log₂ |G_terminal(T)| = T³/72 + O(T²).
```
The coefficient is independent of the stopping phase. Thus this is a rank-changing, genuinely interacting six-rung clock, but a predictable one, not a halting-problem reduction.

A second exact readout: the terminal binary character rank equals 3+q plus (0,1,1,2,1,2)[j] when q≥1; in q=0 the S_3 exceptions lose one character at j=1,3. This is immediate from rectangular perfectness, a single W_b swap character, and a single S_b axis-flip character for b≥4.

Archive transfers: [e=2 Ferrers timer](shannon-perfect-rotation-e2-first-complete-rung-exact.md) allows repeated merges and variable delay; the ternary feedback renames the third deposit before any fourth one can arrive. [Joint tournament move squares](../05-knowledge/results/chanpak_joint_move_squares_20261201/README.md) require the input corner to price both simultaneous moves; this is the exact reason the third rectangular deposit survives the swap in this clock. [Operation tetrahedron](../05-knowledge/results/f_g_tournament_platonic_three_to_five_20261208.md) separates the increase in rank from the transport of rank; the last square records which side of the odd-rail cutoff was read, while total order retains the height even when that final flip changes its completion time.