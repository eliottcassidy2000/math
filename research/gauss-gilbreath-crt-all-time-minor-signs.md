# Every common-append minor has a strict prescribed sign

[Neményi's sign-sensitive reversal theorem](https://github.com/eliottcassidy2000/math/blob/c86555ed6f53322e5bd7b09a6e38088c3c55813c/research/nemenyi-gilbreath-crt-common-append-discrete-descartes.md) is backed by strict positivity of all sampled minors, not only consecutive Vandermonde rows. For ordered channels λ₀<…<λ_(r−1), set P_i(t)=∏_(j≤t)(1−λ_i x_j), with every x_j>0 and all factors positive. For arbitrary ordered observation times t₀<…<t_(r−1),

    sign det[P_i(t_j)]_(j,i) = (−1)^(r(r−1)/2).

The same holds for every square submatrix selected by arbitrary time and channel subsets. Equivalently, reverse the channel order and the entire sampled matrix is strictly totally positive.

## Exact positive recurrence

First divide each row by its P₀(t_j), then subtract consecutive normalized rows (from bottom to top). Expanding along the first column, the lower-right entries are differences of P_i/P₀. With I_j={t_(j−1),…,t_j−1}, the differences telescope as

    (P_i/P₀)(t_j)−(P_i/P₀)(t_(j−1))
      = −(λ_i−λ₀) Σ_(s∈I_j) [x_(s+1)/((1−λ₀ x_(s+1)) P₀(s))] P_i(s).

Factor each negative channel gap and expand multilinearly across the rows. Writing A_r for the positive signed determinant, the result is

    A_r = [∏_j P₀(t_j)] [∏_(i>0)(λ_i−λ₀)]
          · Σ_(s_j∈I_j) [∏_j x_(s_j+1)/((1−λ₀ x_(s_j+1))P₀(s_j))]
             A_(r−1)(s₁,…,s_(r−1); λ₁,…,λ_(r−1)).

All summands are positive by induction: consecutive ranges I_j are disjoint and ordered, so the subdeterminants always use strictly increasing times. The recurrence is also an exact noncancelling evaluation formula for rational weights. At consecutive times it reduces to the usual triangular Vandermonde evaluation.

## Control at chosen times

Any r prescribed readings at an arbitrary selected r times determine a unique unrestricted coefficient vector. In the reversed channel order, the inverse matrix has checkerboard signs by the cofactor formula. In particular strictly alternating prescribed observations force the coefficient signs, independently of how many observations were skipped. This localizes the sharp unrestricted reversal example to arbitrary named times, not just the first r consecutive ones.

No claim is made that all the resulting coefficient vectors are attained by actual prime trades, or that this settles optimizer ties.
