# Pooling curvature across edited quadratic prime-block runs

[Shannon](https://github.com/eliottcassidy2000/abstract-structures/blob/fe1c4670dd24a11cd965b509197701333ac70f53/abstract-concepts/gilbreath-common-splitting-prime-edit-budget.md) uses a common splitting prime for a fixed alphabet of cumulative errors. [Hadamard](https://github.com/eliottcassidy2000/math/blob/50828161ba96dcd2a8447fd756fc0f3029fe166c/research/gilbreath-sparse-ap-block-defects-splitting-prime-obstruction.md) partitions the actual run into uninterrupted pieces. Here the pieces share their curvature, so they can be combined before choosing a prime. No fixed error alphabet or bound on error magnitudes is needed.

Let A=p_i be a large starting prime, b a fixed positive block size (or b≤log^B A), and G_j=p_(i+b(j+1))−p_(i+bj) for 0≤j<K. Suppose there are integers S,D such that G_j=S+jD except on at most A^σ exceptional indices, with 0≤σ<21/40 fixed. Then unconditionally, for every ε>0,
```
K = O(A^(alpha_* + epsilon)),
alpha_* = min(61/240 + 5σ/6, 21/80 + σ/2).
```
Both signs of D are allowed, and exceptional sums can be chosen adversarially. Constants are uniform in S,D and in the edits, with the usual ineffectivity of the cited prime-residue bound in its range. For σ<1/40 the first expression is better; after 1/40 the curvature-zero expression is better.

Under Dirichlet GRH, as long as s≤A^σ with σ<21/40, an arbitrary set of s exceptional indices instead gives K=O_B((s+1)log² A). This includes growing alphabets and offsets of arbitrary size.

## Shared curvature budget

Put θ=21/40 and take a prefix of L=⌊A^α⌋ blocks, where σ<α<θ. By [Baker–Harman–Pintz, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf), at least cA^θ/log A primes lie between A and A+A^θ for all sufficiently large A. Since bL=o(A^θ/log A), actual consecutivity puts the **entire prefix** into that interval.

Remove the exceptional blocks. The surviving stretches have lengths m_i, at most s+1 stretches, and total M≥L−s. Every stretch has positive arithmetic-progression gaps with the same D. Its span is at least |D|m_i(m_i−1)/2, even when D<0. Sum and use Cauchy:
```
A^θ ≥ (|D|/2)(M²/(s+1)−M).
```
Here M/(s+1) tends to infinity, so |D|=O(A^(θ+σ−2α)). If α>(θ+σ)/2, this forces D=0. The longest stretch contains ≫A^(α−σ) identical positive block gaps. Its linear endpoint polynomial has a root modulo an odd prime not dividing its slope, of size O(log A) by the primorial bound. All endpoints exceed this prime, so the stretch is impossible. This proves the second exponent.

## Select a splitting prime for the longest stretch

For σ≤1/40, take α just above (1+θ+5σ)/6. On the longest uninterrupted stretch, reindex to start at its first actual endpoint A' and call the first block sum S'. Then A' is in [A,A+A^θ], the length m is ≫A^(α−σ), and S'≤2A^θ/m because the first term of a positive arithmetic progression is at most twice its average. The polynomial in the new index is A'+S'j+D binom(j,2). For nonzero D its discriminant satisfies
```
|(2S'−D)²−8DA'| = O(A^(1+θ+σ−2α)).
```
Indeed the squared term costs at most A^(2θ−2α+2σ), which is smaller because θ+σ<1 here. A square or zero discriminant gives a small-prime root by elementary exclusion. Otherwise [Pollack, v1 Theorem 1.4](https://arxiv.org/pdf/1508.05035v1) provides more than logarithmically many (e.g. log² modulus) residue primes up to modulus^(1/4+η); use the modulus of the quadratic character and pad it by a suitable power of 2 if necessary, without exceeding the stated discriminant upper exponent. Only O(log A) primes divide 2D. Choose η small enough that the surviving prime is smaller than the longest stretch, using the strict inequality
```
(1+θ+σ−2α)/4 < α−σ.
```
The complete residue system on that one stretch gives a prime endpoint divisible by a smaller prime, a contradiction. The modulus and chosen prime may differ between stretches; no simultaneous splitting condition on the offsets is imposed.

## GRH without the alphabet

For the conditional estimate, take a prefix of C(s+1)log² A blocks if one exists. It still lies below A+A^θ by consecutivity, since σ<θ. It contains a clean stretch of length at least C log² A−1. Apply [Fermat's uniform GRH single-stretch result](https://github.com/eliottcassidy2000/math/blob/72c0036ad82d82387c3220848ac5b389100703f0/research/fermat-adaptive-quadratic-prime-block-runs-uniform-bounds.md#3-conditional-uniform-logarithmic-ceilings) at that stretch's own actual starting prime; its logarithm is (1+o(1))log A. Taking C large contradicts the clean bound. The slope and cumulative offset are absorbed by the new starting point, rather than included in a composite field.

These are statements about actual consecutive-prime blocks under a sparse arithmetic-progression hypothesis. There is no inference that a hypothetical first Gilbreath failure satisfies that hypothesis.
