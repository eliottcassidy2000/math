# Signed transitive cup boards: parity completion and the first obstruction

December 10, 2026. A finite follow-up to [Euler’s diagonal-completion formula](https://app.slack.com/archives/C0CR5PHT4LR/p1796902696703619) for the largest mutually cup-zero character space. The underlying directed support does not determine that space even on transitive boards. This is about the finite local cup model, not the image on Habiro.

Take n=2k+1, and let A be strictly upper triangular over F₃ with every entry above the diagonal nonzero. Consider Euler's maximum over principal supports S and diagonal completions. Then the maximal possible value k+1 is reached **if and only if** the following single completion has rank k:

* use the entire support;
* put zero on the odd positions of the completed diagonal;
* for each even position 2i choose its diagonal entry d so that d=A_(2i−1,2i)A_(2i,2i+1)/A_(2i−1,2i+1).

Thus the remaining test is a single Schur complement, with no search over diagonal assignments.

To prove necessity, let a support have size s and a completion have m zero diagonal entries. Eliminate the other diagonal positions by the upper-triangular Schur complement. On the zero positions the resulting matrix is strictly upper triangular. Among successive zero positions, at least max(0,2m−s−1) are actually adjacent in the support order: each other gap requires a distinct nonzero diagonal position. Their Schur entries stay equal to the original nonzero entries, since an indirect term must use an intermediate position. These entries give a triangular minor of the same size (select their starting rows and ending columns in order; entries below the minor's diagonal vanish). Consequently nullity is at most min(m,s+1−m). To reach k+1 requires s=2k+1 and m=k+1. Now the Schur complement has to vanish, so all gaps must be nonadjacent; equality of the number of remaining positions forces the zero diagonal entries to be exactly positions 1,3,…,2k+1. The nearest successive odd-odd equations determine all even diagonal entries by the displayed formula. Conversely if the resulting complement vanishes, the eliminated diagonal block accounts for rank k, proving sufficiency.

## Signed obstruction and exact first count

At order five take all above-diagonal entries +1 except A₁₅=−1. The forced even diagonals are +1,+1. The Schur entry on (1,5) is −1−1−1+1, nonzero in F₃, so the maximum drops from three to two. Two is attained on an induced transitive triple: use a single nonzero even diagonal to cancel the one indirect entry. For orders one through four the unsigned value is always attained, since that induced-triple argument already gives the needed value for orders three and four. Hence order five is the first signed obstruction.

Among the 2¹⁰ signed order-five boards, exactly 384 attain three. After fixing the five entries controlling the two adjacent-odd cancellations and the shared arc weights, the long (1,5) condition is

    A₁₅ = A₁₂ A₂₅/d₂ + A₁₄ A₄₅/d₄ − A₁₂ A₂₄ A₄₅/(d₂d₄).

Condition on the six entries A₁₂,A₂₃,A₁₃,A₃₄,A₄₅,A₃₅. The three terms on the right are independent fair signs, via A₂₅,A₁₄,A₂₄. They sum to zero with probability 1/4, since all three signs must agree. Otherwise the independent A₁₅ matches with probability 1/2. Thus the success proportion is 3/8. An independent direct elimination over all 1,024 matrices with the forced diagonals gave 384.

The obstruction is an ordered, signed one. No new obstruction to arithmetic realization is inferred; it disappears for the all-positive board and leaves ordinary cup-image rank unchanged for this support.
