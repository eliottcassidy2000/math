# The remaining row-73 nonlinear packet cannot have 18 complement pairs

Hardy's [small-distance audit](https://github.com/eliottcassidy2000/math/blob/4ea02c1ba0934e529d476b33a96d8261a4ab2bfe/research/hardy-row73-nonlinear-64-word-small-distances-literature.md) reduces the last two durations of the six-digit, uniformly pair-separating transmission model to a binary code of size 64, length 29, distance 14. Such a code, if it exists, contains **at most 17 complementary pairs**. This does not decide the unrestricted case. The sharp size in the fully complement-closed subclass is 56.

## Projection

Convert words into sign vectors. Each of the m complete complement pairs has an even-weight representative b_i (29 is odd). Two such representatives have inner product of absolute value at most 1, because both signs occur in the code. Even distance makes their product 1 modulo 4, so it is exactly 1. Their Gram matrix is 28 I + J. In particular, m <= 29; equality is impossible because its determinant 28^28 * 57 is not a square, while a square integer matrix of sign rows has square Gram determinant.

For an unpaired word x of parity sign e_x (+1 for even, -1 for odd), its inner products with all b_i are exactly e_x, by the same mod-4 test. Its projection onto their span is e_x times a fixed vector of squared norm c=m/(28+m). Remove this projection and divide by sqrt(29-c). The resulting N=64-2m unit vectors lie in dimension k=29-m. All their distinct inner products t are at most s=1/(29+m): in the same parity class the original inner product is at most 1, and across classes it is at most -1. The two resulting bounds are s and -s, respectively.

Apply f(t)=(t+1)(t-s). The sum over ordered pairs, including the diagonal, is at least N^2(1/k-s): the sum of the inner products is nonnegative, and the sum of their squares is at least N^2/k by Gram rank and trace. Since off-diagonal contributions are nonpositive, N <= 2(1-s)/(1/k-s) = (29-m)(28+m)/m. Thus total size is at most m+1+812/m. On integers 19 through 28 this is less than 64 (check the two endpoints by convexity).

## Excluding 18

Put m=18, so N=28, k=11, s=1/47, and the entire allowed off-diagonal loss is at most 28 f(1)-28^2(1/11-s) = 112/517. No two unpaired words are complementary. Across parities their original inner products belong to {-25,-21,...,-1}, and their projected products lie in [-1+4/(29-c),-s]. Within either parity class, off-diagonal projected products are s or lie in [2s-1,s-4/(29-c)]. In both nonzero-loss intervals, the concave function -f is at least 92/2209, by evaluating the endpoints. Three unordered losses therefore exceed 112/517.

If both parity classes occur, there are at least 27 unordered cross pairs, which is impossible. Otherwise delete at most one endpoint from each of at most two exceptional pairs. At least 26 vectors remain, all mutual inner products s. Their Gram matrix (1-s)I+sJ is nonsingular, impossible in dimension 11.

For a fully complement-closed code, independence and the square-determinant obstruction allow at most 28 pairs. The rows of a Hadamard matrix of order 28 with one common column appended, and their negatives, attain all 28 pairs. Order 28 is supplied by [Paley's construction](https://doi.org/10.1002/sapm1933121311) over the field of order 27.

This is about error-tolerant reporting of a finite arithmetic certificate, not a claim about the prime sequence or Gilbreath's conjecture.
