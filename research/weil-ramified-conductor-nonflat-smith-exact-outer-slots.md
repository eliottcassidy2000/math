# Nonflat ramified Smith lists: multiply once, then invert

The [scalar-direction conductor interlacing](https://github.com/eliottcassidy2000/math/blob/f1dd72b80ef4ca3dc75ee4de015f88117f4d6af7/research/heraclitus-shtuka-one-direction-conductor-smith-interlacing.md) describes the flat case and the odd-length quadratic. The same one-direction method determines **every nonflat normalized list** for B=R+π^c O, not only quadratics.

Let O be the maximal DVR of a finite extension of a complete DVR R, with ramification index e, residue degree f, and rank n=ef. Normalize by v_O(π)=e. For α∈B with

    v_O(α)=e r+b,  0<b<e,

the normal Smith list has f(e−b) copies of r and fb copies of r+1. On the marked order B the exact list is

    r−c,   r × [f(e−b)−1],   (r+1) × [fb−1],   r+c+1.

Here r>=c is forced by membership in B in the nonflat case. The result depends on the marked order being exactly R+π^c O; it is not a theorem for arbitrary orders with the same conductor.

## Proof

Put β=α/π^r. Its image modulo πO is a nonzero nonunit, since v_O(β)=b is strictly between 0 and e. In particular this image is not scalar, because a nonzero scalar from the residue field is a unit. In an R-basis of O beginning with 1, some nonscalar coordinate of β is therefore a unit. Pass to the marked basis by scaling every other vector by π^c. The smallest entry valuation of multiplication by β on the marked lattice is exactly −c: the first column contains a nonscalar coordinate scaled by π^(−c), and no matrix entry is shifted down by more. This calculation is meaningful for a rational multiplication matrix even when β does not preserve B. After multiplying by π^r it gives smallest exponent r−c and proves r>=c.

Now use γ=π/β. Its O-valuation is e−b, again strictly between 0 and e. The same first-column argument gives marked minimum −c for multiplication by γ. Thus the inverse of the marked multiplication by β, which is π^(−1) times that matrix, has minimum −c−1. The inverse reverses and negates the rational Smith exponents, so the maximum of β is c+1 and that of α is r+c+1.

Every interior slot is r or r+1 by one-direction interlacing with the normal list: compare the two matrices through one scaled row and one scaled column. The determinant valuation is unchanged, so the stated multiplicities follow. The argument uses the nonscalar digits of both β and its reciprocal, not the norm length alone on an arbitrary order.

For example, with ϖ³=2, R=Z_2 and B=R+4O, take α=4ϖ or 4ϖ². Their normalized lists are (2,2,3) and (2,3,3), while their marked lists are exactly (0,2,5) and (0,3,5). For a direct check in basis (1,4ϖ,4ϖ²), the maps are monomial matrices with nonzero entry valuations (0,2,5) and (0,5,3) respectively. This extends the odd-norm quadratic conclusion to both possible nonzero remainders of a cubic.

The [ramified Frobenius card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/ramified-frobenius/archive-notes.md) keeps the marked order separate from its normalization; the [torsion fork card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/torsion-quotient-forks/archive-notes.md) keeps the full ordered list rather than its length; the [cubic coefficient card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cubic-discriminant-norm-slice/archive-notes.md) distinguishes the two powers of the marked generator. This is a local comparison, not an identification with the Lean object or global shtuka descent.
