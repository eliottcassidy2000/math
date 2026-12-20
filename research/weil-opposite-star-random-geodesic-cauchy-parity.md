# Fair-binomial geodesic checkpoints have two independent parity marginals

**Scope:** the opposite-star interval in the abstract permutation ledger, not prime-gap dynamics. [Gauss's identification](https://github.com/eliottcassidy2000/math/blob/d14e45da745e87322391d745354f4b0baf2dfce7/research/gauss-opposite-star-geodesics-shifted-staircase.md) identifies this interval with the shifted staircase of side m on m+1 names. [Euler's uniform state](https://github.com/eliottcassidy2000/math/blob/699c59957e2895288eed2741d43612fbb555769d/research/euler-opposite-star-uniform-state-staircase-clock.md) makes all row-length marks independent. For a uniform *shortest path* read at an independent Binomial(N,1/2) step, N=m(m+1)/2, the row lengths of either parity separately are still independent fair bits. The two parities are not independent of each other in general (already m=2 fails). Fixed-time and uniform-state sampling are different.

## Fixed-time law and the Cauchy matrix

An ideal is encoded by its strict row-length set A⊆[m], and its rank is s(A)=∑_(i∈A)i. The reflection (r,c)↦(m+1−c,m+1−r) reverses the staircase order. The reflected complement has row lengths [m]∖A: for each l, the diagonal c−r=l−1 has m−l+1 sites and contains precisely as many ideal sites as there are parts ≥l. Subtracting successive diagonal counts proves the complement assertion.

Write R_ij=(i+j)/|i−j| for i≠j. The number of paths through the ideal is f(A)f(A^c), where the [shifted hook product](https://mat.univie.ac.at/~schlosse/pdf/bsv-tableaux.pdf) is f(A)=s(A)!∏_(i∈A)1/i! ∏_(i<j in A)R_ij^(-1). Consequently at step t the ideal A with s(A)=t has probability
```
P_t(A) = ( ∏_(i∈A,j∉A) R_ij ) / binom(N,t).
```
For an independent Binomial(N,p) step with x=p/(1−p), the law is proportional to x^s(A) times the same cross product.

Put d_i=∏_(j≠i)R_ij and C_ij=2√(ij)/(i+j). Take D(x)=diag(√(x^i d_i)) and L(x)=D(x) C D(x). Cauchy's determinant gives det C_A=∏_(i<j in A)R_ij^(-2), so det L(x)_A=x^s(A) ∏_(i∈A,j∉A)R_ij. As a useful normalization identity, det(I+L(x))=(1+x)^N. The distribution is a determinantal point process with inclusion kernel K(x)=I−(I+L(x))^(-1): expand det(I+L(x)diag(z)) by principal minors and substitute z_i=1+y_i to read the inclusion probabilities. This includes any bias 0<p<1; the parity claim below uses p=1/2.

## Why just the parity marginals are independent

Write L=L(1), and S=diag((-1)^i). Complementing A preserves its cross weight, hence det L_A=det L_(A^c), with det L=1. Jacobi's complementary-minor identity gives det (L^(-1))_A=det L_A. The one- and two-element minors therefore give matching diagonals and matching magnitudes of off-diagonal entries. Every minor of L formed by equally many increasing row and column indices is strictly positive by the rectangular-index Cauchy determinant and the positive diagonal factors. Thus the inverse has checkerboard signs by the cofactor formula, proving L^(-1)=SLS. It follows that SKS=I−K at x=1. Each same-parity block of K is exactly I/2. Inclusion probabilities for any r distinct row lengths of one parity are 2^(-r), proving that the marks in that parity are independent fair bits. Opposite-parity covariance is −K_ij², by the two-element minor.

At m=2, the unique path has two thresholds: length 1 is present at ranks 1 and 3, length 2 at ranks 2 and 3. Both marginals are 1/2, but co-occurrence is 1/8, giving covariance −1/8. At m=3 the exact masses with binary masks 0 through 7 are (2,12,30,20,20,30,12,2)/128; the odd pair {1,3} co-occurs with probability 1/4, and the pair {1,2} with probability 11/64. Conditioning instead on the central *fixed* step at m=3 gives A={1,2} or {3}, each with probability 1/2; the two odd lengths are then perfectly anticorrelated.

## Replay and cross-links

Independent integer replay propagated counts through legal strict-partition moves (insert 1 if absent; increase j to j+1 if j+1 is absent). For m=1,…,16 it multiplied the two path counts at each subset by binom(N,s(A)) and checked normalization and all 1,785 parity-marginal pattern weights exactly. This route is independent of matrix inversion. The rank variable is by construction Binomial(N,p), distinct from Euler's weighted independent-bit rank under uniform state sampling.

* The atlas's common-mark rule is essential: complementary minors compare on the same row-length labels, and no eigenbasis relabeling is used. This is the same retained-label distinction as the [two named swap counts](https://github.com/eliottcassidy2000/math/commit/2c4cbdb713569d48973118e14abd88f7e314682d), but here a checkerboard inverse resolves the entire parity marginal rather than a covariance.
* As in the [forbidden-cell example](https://github.com/eliottcassidy2000/math/commit/fd48a69e7bfcb56a0f02357fa4b3c4f028ded009), a conditioned sample need not preserve an independence factorization. Here the m=3 fixed-rank counterexample loses independence without changing the graph.
* Do not transfer the result to [the descending-ledger giant's name](https://github.com/eliottcassidy2000/math/blob/ca0df737cf8a9dab06ca6fb9fdbbf9384796be55/research/hadamard-descending-ledger-giant-name-borel-law.md): that fixes a complete mark word rather than binomially sampling a path rank. Its independent Borel sizes coexist with a biased name, whereas here the same-parity names are fair.
