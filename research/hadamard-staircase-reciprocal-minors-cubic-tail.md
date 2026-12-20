# The staircase's higher-read coefficients have a cubic tail

The [squared reciprocal cofactor rule](https://github.com/eliottcassidy2000/math/blob/24c9cd701acfa5ad54de183bcd17aaf34a46df5b/research/euler-staircase-five-read-reciprocal-area.md) has a normalization and a quantitative truncation bound at every order. Fix r active sites A={a_1,…,a_r} of one parity. For any r−1 distinct inactive sites J of the other parity, let

    W_A(J)=det[ 1 | B_(A,J) ]²,    B_(a,j)=(2/π)/(a−j).

This is the magnitude of the first-order coefficient. Then Σ_J W_A(J)=r. Moreover W_A(J)/r is the law of a rank-(r−1) projection determinantal process. Its expected occupancy at j is exactly

    (4/(π² r)) Σ_(a<b in A) (a−b)² / [(a−j)²(b−j)²].

Thus with the active sites fixed, the fraction of total coefficient weight lost by discarding all inactive sites |j|>R is

    [4/(3π² R³)] Σ_(a in A) (a−mean(A))² + O_A(R^−4).

For r=1 no inactive site is needed and the loss is zero.

## Proof

The rows of B are orthonormal on the infinite opposite-parity columns. A row has squared norm (4/π²)Σ_(odd j≠0)1/j²=1. For two active positions a≠b the cross sum is the absolutely convergent difference, divided by b−a, of two symmetric reciprocal sums over the same parity class; their shifted endpoints differ by O(1/R), so the result is zero.

Choose an orthonormal row basis of the active mean-zero subspace, producing an (r−1)-row matrix U from B_A. Its rows are still orthonormal. An orthogonal change of the active basis with first direction the normalized all-ones vector gives W_A(J)=r det(U_J)². Cauchy–Binet gives the normalization (finite truncation then a nonnegative limit), and the same identity with column weights gives the projection kernel P=UᵀU=B_Aᵀ(I−11ᵀ/r)B_A for the normalized set. The one-site rate is the squared norm of the centered reciprocal column; use Σ_a(x_a−mean x)²=r⁻¹Σ_(a<b)(x_a−x_b)² to get the exact pair formula.

For large |j|, P_jj=(4/π²)Σ(a−mean a)²/j⁴+O_A(|j|^−5). Summation on one parity on both sides gives the expected outside count in the displayed asymptotic. The difference between this mean and the probability of seeing any outside site is at most E[binom(outside count,2)]≤(∑outside P_jj)²/2 by the two-site minors. For an explicit upper bound when |a|≤D and R>D, one may also sum (4/π²)Σ(a−mean a)²(|j|−D)^−4 over that parity. This proves a cubic total-tail cutoff, rather than the reciprocal-column squared norm's naive inverse-linear tail: the all-ones column cancels the common 1/j piece.

For the five-read stencil A={0,2,4}, the conditional lost fraction is 32/(3π²R³)+O(R^−4); unnormalized lost coefficient mass is three times this. This controls truncation for a fixed active set. Searching all active configurations and optimizing adaptive policies remain separate. The calculation is local to the staircase comparison, not a statement about actual prime adjacency.
