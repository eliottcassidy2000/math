# One deterministic marked Gram evaluation recovers every local Smith grade

[Hadamard's marked Gram polynomial](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6c28984986ef1947f038af4f34a55527d890e6ee/notes/marked-gram-determinantal-content-and-local-smith-recovery.md) records each squared minor and makes random local evaluation possible. There is also a deterministic **one-variable, one-evaluation** read, with polynomial-degree exponents, valid uniformly after any named row or column erasures.

Let A be m×n over Z_p. Use row weights x_i=u^(Bi), column weights y_j=u^j, with labels starting at 1 and B=1+n(n+1)/2. Keep original labels under erasures. Define C_k(u) as the coefficient of t^k in det(I+t Y A^T X A), with erased weights set to zero. Let s_k be the minimum p-valuation of the surviving k-minors, finite iff k is at most the surviving rank. Then
`
     p^(-2s_k) C_k(u) mod p is a nonzero polynomial,
`
and its lowest u-exponent is contributed by **exactly one surviving minimum-valuation minor**. All degrees in u are at most D=min(m,n)(Bm+n). This is substantially smaller than using a distinct exponent for every possible pair of row and column subsets.

## Why the first exponent cannot cancel

Erase rows and columns first, retaining their weight labels. Use a local Smith factorization A=U diag(p^λ) V in increasing order, with U,V unimodular. The normalized k-th exterior power modulo p keeps precisely the size-k diagonal index sets with smallest λ-sum. Each such set contains the a indices whose exponent is strictly below λ_k and chooses k−a among the indices tied at λ_k. The right exterior matrix is invertible modulo p, so for a specified row set I there exists a minimum-valuation minor with that row set iff at least one minor of U[I,*] on those diagonal index sets is nonzero modulo p.

Those eligible row sets are the bases of a **linear matroid**: keep the a forced columns of U mod p, and replace the tied columns by k−a generic linear combinations, with independent indeterminates as coefficients. Cauchy–Binet shows a row determinant of this k-column matrix is nonzero over the rational function field exactly when one of the allowed row minors was nonzero. Indeed distinct tie subsets multiply distinct maximal minors of the generic coefficient matrix, which have disjoint monomial supports. This argument includes a full tie or no partial tie. Because row labels are distinct, the greedy independent-set scan has a unique minimum-weight basis: every basis with its indices listed in increasing order is componentwise no earlier than the greedy list, and a different basis is strictly later at some index. Thus one row set uniquely minimizes Σi among all minimum-valuation minors.

Now freeze those k rows and apply local Smith to the k-row submatrix. Its minimum-valuation columns are the bases of the rank-k row space of the first k rows of its right Smith matrix modulo p. Here the Smith factor on the right of the k rows simply scales every full determinant by the same total p-power. The same greedy argument selects a unique minimizing Σj. The choice of B makes the row cost dominate every possible column-cost difference. Thus exactly one minimum-valuation minor supplies the least exponent among normalized surviving terms, and its square is a nonzero coefficient over every residue characteristic, including 2.

## Two deterministic local reads

1. **Unramified.** Pick any residue element of degree greater than D over F_p and lift it to u in the corresponding unramified extension. No nonzero polynomial of degree ≤D over F_p vanishes there. Hence v_p(C_k(u))=2s_k for all finite grades, at once. For each fixed prime, the same u and weights work after every erasure bank, with adequate precision. A larger field is not a claim about arithmetic heights.
2. **Totally ramified with no larger residue field.** Adjoin u with u^e=p, e>D, and use the integer valuation v_u(u)=1. The least valuation term at finite grade is uniquely the isolated minor just proved: any larger minor valuation changes the valuation by at least 2e, too large for any shift of the bounded exponents. If its exponent is j_k, the value is v_u(C_k(u))=2e s_k+j_k. Division by 2e and taking the floor recovers s_k. The remainder also records the winning additive exponent, not necessarily the whole named minor.

The successive differences of s_k are the local Smith exponents. Zero grades and reductions still have to be read to adequate precision. These two constructions are deterministic alternatives to the shorter random extension; they do not say that the unmarked Gram determinant, or every numeric specialization over Z_p itself, is safe.

Transfer note: the smallest valuation grade picks a flag-matroid witness before taking any scalar Gram read. This is a local comparison/precision result, not an absolute shtuka or a global positivity statement.
