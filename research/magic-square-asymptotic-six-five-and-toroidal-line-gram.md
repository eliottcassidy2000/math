# Why 6 and 5 appear in the magic-square asymptotic

Source: [Counting normal magic squares and sampling them exactly in polynomial expected time, Theorem 1](https://hexagonmath.org/pdf/2612.02747), December 16 preprint. For labeled normal squares it reports M_n ~ (n²)! · (n/e) · (6/π)^n · n^(−5n). The multiplier is n/e, not 1/(en). Below is the exact covariance and a wrapped-diagonal extension; the preprint is the source for the local limit and its fourth-cumulant correction, not these covariance calculations alone.

## The two constants are different invariants

Let N=n² and fill the positions by a uniformly random permutation of 1,…,N. For any two zero-total position weights F,G, the covariance of their two weighted sums is τ²〈F,G〉, where τ²=N(N+1)/12. Indeed the population variance is (N²−1)/12 and the pair covariance at distinct positions is minus that variance divided by N−1. Thus τ² is the population variance multiplied by N/(N−1). In particular the 12 is the second moment of a centered unit uniform interval, not a number of symmetries.

A length-n line with the constant removed has squared norm n−1. Its variance is of order n·n⁴/12=n⁵/12. Thus **5=4+1**: the squared scale of the labels is n⁴ and a line has n positions. One Gaussian point read brings (6/π)^(1/2)n^(−5/2); **6=12/2** from inverse variance and the Gaussian 2π. Two additional line reads bring 6/(πn⁵), consistent with the stated magic/semimagic ratio. Neither the line count nor the arithmetic mean of the labels produces 6.

Keep n−1 centered rows and n−1 centered columns. Both Grams are nI−J with determinant n^(n−2); the cross Gram is zero. A permutation transversal contains one cell in each row and column; its centered incidence vector is orthogonal to both blocks. For two transversals with f common cells their residual inner product is exactly f−1. The main and anti-diagonal have f=1 at odd n and f=0 at even n, so their residual Gram is
```
[[n−1, −1_(2|n)], [−1_(2|n), n−1]].
```
This is an exact **linear projection** for the permutation covariance, not an assertion that spherical Gaussian conditioning is exact. The paper's local-limit step is separate. The Gram cofactor also shows why n multiplies the final (6/π)^n n^(−5n) instead of dividing it. The e^−1 in the preprint comes from the fourth-cumulant correction, not from either of these two constants.

## A modular-table experiment with two whole banks of diagonals

On the torus Z/n×Z/n use the n lines y=x+a and n lines y=−x+b, with their constant weights removed. Within either bank the full Gram is nI−J. Across the banks solve 2x=b−a.

- **Odd n:** the solution is unique, so the cross Gram vanishes. Each bank has the one relation that its n centered lines sum to zero; there is no extra shared relation.
- **Even n:** there are two solutions when a,b have the same parity and none otherwise. The cross Gram entries are (−1)^(a+b), a rank-one outer product. The centered checkerboard χ(x,y)=(−1)^(x+y) is exactly the same alternating sum of lines in both banks. There is **one and only one extra dependency**: each bank spans n−1 dimensions and the combined rank is 2n−3. Indeed on the alternating direction in each bank the joint Gram is [[n,n],[n,n]], and on the remaining within-bank zero-sum directions it is nI.

Even the partial-bank criterion is exact. Keep m and k lines respectively, with 0<m,k<n, and let u,v be their alternating sign sums. At even n their joint Gram determinant is
```
n^(m+k−2) (n−m)(n−k) · [1−( m/n + u²/[n(n−m)] )( k/n + v²/[n(n−k)] )].
```
At odd n replace the bracket by one. This follows by inverting nI−J and applying the determinant formula for a rank-one correction to the Schur complement. Each factor subtracted from 1 is at most one since |u|≤n−m and |v|≤n−k (sum over omitted lines). Equality holds exactly when *both omitted sets are individually monochromatic in parity*. One omitted line from each bank therefore leaves a hidden dependency at even n; omitting one line of each parity from one of the two banks removes it. This predicts the exact rank of these tests, not the asymptotic count of pandiagonal magic squares.

## Connections by mechanism, not just matching numerals

- **Six independent bits versus six from Gaussian normalization.** The [marked rank-five tournament spine](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/research/two-64-cubes-paley-27-cubic-discriminant.md) leaves six free chords and therefore 64 boards. Here six is not a bit count. The structural transfer is to count independent marks *after* splitting off common registers. The even torus is a witness against counting line constraints mechanically.
- **One lost bit shared by two geometric views.** The [physical parity trades on the Moore 8×8 palette](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/research/moore57-small-physical-parity-trades-eight-by-eight.md) distinguish actual shared signs from isolated row tests. The torus has an explicit version of the same bookkeeping: χ can be read from either slope, and is the *entire* common linear register. This does not identify magic-square filling with Moore completion.
- **Five at the end of two different scale counts.** The [Beal six-flag reduction](https://github.com/eliottcassidy2000/math/blob/678b19680c14cadaef59352f62a94eee0ac9c8c2/research/beal-six-flags-level-five-stabilizer-and-lift.md) fills P¹(F₅) since |P¹(F_p)|=p+1; its first lift restores the marked group. Here five is a variance exponent, not a finite-field size. The link is that the choice of additive carrier changes what survives projection. In one case it is integral symmetry; in the other the same coefficient calculation gives exact orthogonality at odd n and a single mode at even n.
- **Slopes over integer and finite-field squares.** The [Parker field and integer-lift work](https://github.com/eliottcassidy2000/math/blob/1af639e29989b45d16b44ca2bdeca23df9111ce1/05-knowledge/results/session55_parker_fields_integer_lifts_20261025/README.md) is a separate integer-lift setting for finite-field masks. In a field, two different slopes intersect once; over a cyclic composite ring the relevant test is whether their difference is a unit, with the lost modes measured by the kernel. The exact two-slope calculation above is the ±1 instance, where the obstruction is the 2-torsion of the index ring.
