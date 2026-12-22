# The weak cyclic seam resolves into individual exponentially small modes

[Gauss's seam determinant](https://github.com/eliottcassidy2000/math/blob/26de33554dd6091503bfaf153d7a3d9adc4696b8/research/gauss-cycle-seam-invisible-dpp-determinant-moving-prime-weight.md) gives the total log determinant missed by local DPP convergence. The invisible contribution resolves into a fixed number of separately priced modes.

Let P(z)=a_0∏_{i=1}^d(1−a_i z), with distinct nonzero complex a_i, |a_i|≠1, a_0≠0. Let S_n(t)e_j=e_(j+1) for j<n, S_n(t)e_n=t e_1, with t=(1/2)e^(−γn), γ>0 fixed. Among the singular values of P(S_n(t)) precisely k=#{i:|a_i|>1} vanish with n. Order b_i=min(γ,log|a_i|) for those i in decreasing order. The i-th smallest singular value is Θ(e^(−n b_i)); all the other singular values are uniformly bounded below. Consequently for the positive contraction built by squaring and fixed normalization, the i-th eigenvalue pays rate 2b_i separately. Repeated exponents (even due to saturation at γ) cause no change. This is a finite-band spectral statement; no arithmetic factorization or complex phases are recovered from these rates.

## Rank-one inverse strips

The exact inverse of I−aS has entries a^(i−j)/(1−t a^n) for i≥j and t a^(n+i−j)/(1−t a^n) for i<j. For |a|<1 it is uniformly bounded from the norm-convergent geometric expansion. For |a|>1 split it into

    [a^(n−1)/(1−t a^n)] [a^(i−n)]_i [a^(1−j)]_j   minus
    the strictly upper triangular matrix with entry a^(i−j).

The second term has uniformly bounded norm by summable geometric diagonals. The scalar coefficient in the first has magnitude Θ(e^(n min(γ,log|a|))): at equality |t a^n|=1/2 so the denominator lies between 1/2 and 3/2. Partial fractions express 1/P(S) as a fixed linear combination of these inverse factors, with all coefficients nonzero. Thus its unstable contribution factors as L diag(c_i) R*, a k-column left/right boundary matrix each side. The left vectors read geometric progressions inward from the right endpoint, the right vectors read conjugated progressions inward from the left. Their norms are bounded by geometric sums; the first k samples read inward from each endpoint give nonsingular Vandermonde matrices in distinct a_i^(-1) or conjugates, giving a uniform lower singular bound. Therefore their kth-rank product has each nonzero singular value comparable to the corresponding |c_i| by the minimax principle (or reduce by thin QR). Adding the uniformly bounded remainder changes each singular value by at most its own norm. Invert the singular-value list to get the claim. The vanishing singular spaces consequently consist of boundary modes in two well-conditioned geometric spans (the incoming/outgoing sides exchange on inversion).

Taking the sum of the negative rates and comparing with the exact product of 1−t a_i^n exhibits the missing logarithmic mass mode by mode. Norm-based DPP comparisons can still be exponentially small as the seam changes; none sees the separate n-scale logarithms.

## Older lenses
- [Session 197 path endpoint reciprocity](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/session197/path-polynomials/ENDPOINT_RECIPROCITY.md) keeps a directed endpoint rather than just the scalar path sum.
- [Cyclic reflection seam real spectrum stability](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/weil-bsd-cyclic-reflection-seam-exact-spectrum-stability.md) prices a real singular mode separately from a discrete decision.
- [July Vandermonde tail and figurate axes](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/03-artifacts/drafts/vandermonde-tail-polygonal-polyhedral-2026-07-15-S313.md) suggests keeping the actual boundary basis instead of using only a product of its roots.
