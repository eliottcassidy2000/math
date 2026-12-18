# A chord staircase's first-layer Hamilton spectrum identifies the selected cells

For the radius-tip chord at integer R≥3, take the staircase i+j≤R inside the (R−1) by (R−1) positive-coordinate square. Select any subset of its R−2 first circular-cap cells (i,R+1−i), 2≤i≤R−1. These cells all lie inside the circle; being on one antidiagonal, any subset can be adjoined as a Young diagram. Let H_t be the [one-apex tournament Hamilton count with each boundary letter cloned t times](https://github.com/eliottcassidy2000/math/blob/ea720f8020b2b6a2a41c68983c67e060df600cde/research/fermat-chorded-young-staircase-gauss-hamilton-decoder-and-circular-collatz-wedge.md).

**Theorem.** The full H_t spectrum identifies the selected first-layer cells up to reflecting in x=y. In fact, among subsets of size at most k, one count H_t suffices if 2^t>min(R−1,4k) and t≥2. Thus sparse layers can be read at bounded cloning depth independently of radius. This is an identification statement for the specified model, not cofinite coverage in Chan–Pak.

## Inversion from adjacent gap rows

Write the base boundary word as (10) repeated R−1 times, with first letter assigned exponent zero. A cell in row i is the disjoint adjacent swap at the even, one-based position 2(i−1) (the [first-layer exchange calculation](https://github.com/eliottcassidy2000/math/blob/ea720f8020b2b6a2a41c68983c67e060df600cde/research/hardy-chord-first-layer-exchanges-hamilton-gap-two.md) gives the same indexing). Put u=z², d=R−3, A(u)=1+u+…+u^(d+1), and F(u)=Σ_(selected i) u^(i−2). The indicator polynomials of ones and zeros are

    X(z)=A+(z−u)F,             Y(z)=zA−(z−u)F.

The coefficient of z^j in X(z⁻¹)Y(z) for j>0 is the number of 1-before-0 pairs with actual separation j, indexing the gap polynomial one earlier. Write A⁻=A(u⁻¹), and similarly for F. Compare the two first-layer polynomials F,G and let D=F−G, E=F⁻F−G⁻G. The nonconstant difference of the cross-correlation has the following even and odd expressions (the odd component is z times the displayed expression):

    even = A D⁻ + u A⁻ D − 2E;
    odd / z = −u⁻¹ A D⁻ − A⁻ D + (1+u⁻¹)E.

Let e_(t+1) be the coefficient of z^(2t+2) in the difference, and o_t that of z^(2t+1). For all t≥0,

    e_(t+1)+o_t = E_t−E_(t+1).

Consequently equality of all positive gap coefficients implies E_t=0 for t≥0 by descending from the finite support. Laurent symmetry then gives E=0. Substituting back into e_(t+1)=0 gives

    Σ_(j=0)^(d−t) D_j + Σ_(j=t)^d D_j = 0,   0≤t≤d.

Subtracting adjacent identities (including the empty one at d+1) gives D_t+D_(d−t)=0. Use F*=u^d F⁻ and likewise G*. We now have F+F*=G+G* and FF*=GG*. Hence

    (F−G)(F−G*) = F²−(G+G*)F+GG* = 0.

The polynomial ring is a domain, so F=G or F=G*. Reflection indeed preserves every gap coefficient: reverse the word and exchange zero with one. This is the only ambiguity. The exact observable is the combination of the mirror sums and the autocorrelation; either on its own can forget the named layout. The derivation also explicitly recovers both from the observed gap coefficients by the displayed differences.

## One integer read and the number of distinguishable boards

Put q=2^t. The cloned count satisfies H_t=1+P(0)+(q−1)²P(q), where P is the gap polynomial. For two boards with at most k selected cells, every coefficient difference has absolute value at most 4k: in the two Laurent expressions above each coefficient of A D⁻ or A⁻ D has absolute value at most k, as does each coefficient of E. The immediate count bound R−1 on each original coefficient also bounds the difference by R−1. Thus |ΔP(0)|≤min(R−1,4k)<q≤(q−1)² for q≥4. If the count agrees, reduction modulo (q−1)² gives ΔP(0)=0 and hence ΔP(q)=0. A nonzero polynomial with integer coefficient differences strictly between −q and q cannot evaluate to zero at q: divide by its smallest nonzero power and reduce mod q. This proves the one-count result.

With L=R−2 cells, the number of distinct full spectra is (2^L+2^ceil(L/2))/2. At a fixed cell count k it is half the sum of binom(L,k) and the number of mirror-fixed subsets: for even L this is binom(L/2,k/2) for even k and zero for odd k, while for odd L it is binom(floor(L/2),floor(k/2)) with the center prescribed by parity. I directly checked the full separation vectors of every subset through R=16, including 8,256 distinct spectra at R=16.

The [Gauss chord cap](https://github.com/eliottcassidy2000/math/blob/ea720f8020b2b6a2a41c68983c67e060df600cde/research/heraclitus-radius-tip-chord-gauss-cap-square-jumps-chan-pak.md) only counts total cells by radial and chord boundaries; many same-area choices alias before a Hamilton read. The [first-layer gcd decoder](https://github.com/eliottcassidy2000/math/blob/599da2c2f5e98ab1ccaa88630546b1a3324370a3/research/cauchy-first-chord-layer-chan-pak-totient-decoder.md) deliberately folds the same geometric reflection and attaches Collatz's shared-branch transport to the centered *difference*. The present reconstruction recovers the selected unordered offset pairs themselves, not the sign of a Collatz branch, their individual future first descents, or an improved Gauss circle estimate.
