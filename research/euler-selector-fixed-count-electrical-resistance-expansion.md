# The fixed-count electrical bank has a two-term depth correction

Fix the branching bound F≥2 and the number n≥2 of distinct main paths. Put r=ceil(log_F n). By the [balanced electrical-bank theorem](https://github.com/eliottcassidy2000/math/blob/685b083067144c3aa087ff677a1d8e3170dd19fd/research/project11-selector-heavy-bank-effective-resistance.md), a minimum-resistance depth-k prefix tree balances the child counts recursively. For k≥r, choose this balanced tree as a depth-r prefix and pad each terminal leaf with a private tail of length L=k−r. Let G be the n×n matrix whose (i,j) entry is the number of shared edges of their depth-r root paths, including G_ii=r. Let 1 denote the all-ones vector, Π the orthogonal projection onto its perpendicular space, and g=G1. Then

    R_k = k/n + [1ᵀ G1/n² − r/n] − ||Πg||²/(n² k) + O_(F,n)(k⁻²).

Moreover the minimizing leaf weights are

    x = 1/n · 1 − Πg/(nk) + O_(F,n)(k⁻²).

Thus uneven prefixes affect the constant term, even though the best currents tend to equal leaf weights. Their first correction is exactly a centered row-sum mark of the prefix Gram matrix.

## Depth padding and the quadratic problem

After r balanced splits, every vertex has at most one leaf beneath it, so any additional levels are private tails. A unit flow x has energy xᵀ(G+LI)x: each shared prefix edge contributes the square of its cumulative mass, then each private edge contributes its own squared leaf flow. The effective resistance minimizes this quadratic under 1ᵀx=1; for large k its unconstrained solution on that affine plane is strictly positive, as is also clear from the electrical interpretation. Set x=1/n·1+y with 1ᵀy=0. The energy becomes

    L/n + (1ᵀG1)/n² + (2/n)〈Πg,y〉 + yᵀ(LI+ΠGΠ)y.

On the perpendicular space, the optimal y is −(LI+ΠGΠ)⁻¹Πg/n. Expanding the inverse at large L gives both formulas. The constant term is read without constructing G: 1ᵀG1 is the sum of squared subordinate leaf counts over prefix edges.

For binary arity and n=3, the two shallow leaves share one prefix edge and the third shares none with them. The row sums of G are (3,3,2), so the expansion is R_k=k/3+2/9−2/(27k)+O(k⁻²). In fact the two child branches of the root have exact resistances (k+1)/2 and k; their parallel combination gives k(k+1)/(3k+1), agreeing with the expansion.

This is an asymptotic of the optimal heavy bank at fixed path count, not an optimum for the unrestricted whole bundle or an integral-descent theorem.
