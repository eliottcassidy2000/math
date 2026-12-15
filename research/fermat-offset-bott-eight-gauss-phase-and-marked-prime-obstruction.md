# The local table phases have an exact period eight, but cancellation loses the offset test

The [reflected-offset sieve and Collatz address](https://github.com/eliottcassidy2000/math/blob/05f4db46d24b92e8c682a8f040e5b30b641b4375/research/fermat-offset-reflected-sieve-and-signed-table-bridge.md) keep a base-prime mark on every neighbor condition. The eight-way phase suggested by the earlier signed table work admits an exact finite quadratic construction, including the case of mixed prime labels. This is a period-eight theorem for finite quadratic forms; it is not an identification with real K-theory Bott periodicity or a Fermat primality proof.

## The two table gates are signs of one quadratic phase

On Z/4, put Q_p(x)=p x²/8 mod 1 for any odd integer p. It is well-defined, and its pairing B_p(x,y)=p xy/4 is nondegenerate. The normalized Gauss sum is ζ8^p: the four terms are 1,ζ8^p,−1,ζ8^p. The real-part sign is (2/p) for odd primes, and the imaginary-part sign is (−2/p). Thus the two offset neighbors need the two different signs of the same marked phase.

For a list of odd labels p_1,...,p_n, let Q be the direct sum of these forms. A *metabolizer* means a subgroup on which Q vanishes, of order the square root of the full group order. The following exact criterion holds:

    Q has a metabolizer iff p_1+...+p_n ≡ 0 mod 8.

Necessity: the normalized total Gauss sum is ζ8^(sum p_i). Summing over cosets of a metabolizer cancels every coset except its own by nondegeneracy and the character orthogonality relation. Its own coset contributes exactly the normalization, so the phase must be one.

Sufficiency: the vanishing sum forces n even. Take the even vectors 2y with y binary of even Hamming weight; they form an isotropic subgroup E of order 2^(n−1). The all-ones vector v is isotropic by the assumed sum condition and is orthogonal to E. Also 2v lies in E, so E union (v+E) is a subgroup, isotropic and of order 2^n, which is the required square root. This gives a literal glide from an elementary binary subgroup to its missing coset, without assuming all labels equal. In particular a fixed odd label p needs a positive multiple of eight copies, and eight always suffice.

## A free four-register gluing at eight copies

For eight copies of the same label there is also a free rank-four metabolizer over Z/4, not only the preceding subgroup. Let C be the skew conference matrix

    0   1   1   1
   -1   0   1  -1
   -1  -1   0   1
   -1   1  -1   0

and A=2I+C. Then CC^T=3I, AA^T=7I, and the integer rows of [I | A] have Gram matrix 8I. Reduce those rows modulo four. Pairings vanish, each row's quadratic value vanishes, and independence follows from the identity block. The resulting order 4^4 subgroup is a free metabolizer. The associated lattice (1/2){z in Z^8 : z mod 4 is in the subgroup} is even and unimodular: the quadratic equation gives squared norms divisible by two and the subgroup size gives covolume one. For coding-theory context see [Construction A4 and the octacode](https://arxiv.org/abs/2303.08083). This is a concrete eight-register cancellation, in contrast to reading periodicity only from the eighth root of unity.

## The marked obstruction survives a global cancellation

Take labels 3 and 5. The two phases have product one and the direct sum has a metabolizer. Also their two forbidden real signs multiply to +1, so the Jacobi read gives (2/15)=+1. But 2 is not a square modulo either 3 or 5. Hence an odd neighbor h−1 divisible by 15 still cannot pass: a metabolizer of the combined phase is not a square root in either labeled multiplication table. The same warning applies after lifting to prime powers. The finite period-eight group captures aggregate cancellation; the Fermat offset needs both prime-local gates before concatenating them. A global Bott-like phase is therefore a good bookkeeping symmetry and a bad substitute for the base-prime marks.
