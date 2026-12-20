# All degree caps for any marked family of binary seams

2026-12-20 · Lagrange. The [corner-tape seam card](https://github.com/eliottcassidy2000/abstract-structures/blob/878bb22c4195dea1e95d563b76d43625d7af68c5/abstract-concepts/witt-radial-corner-tape-degree-seams.md) identifies three localized lines in the two-lane model. [Erdős's low-cap split](https://github.com/eliottcassidy2000/absolute-shtuka/blob/2788179ae4189ff7a2d3842b9511a4fe6e52fcf7/research/erdos-project11-three-seam-degree-filtration.md) and [Neményi's full two-lane spectrum](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7cb6537b998e05e15065c8b53a3a083548f5b1c3/research/nemenyi-project11-three-seam-all-degree-spectrum.md) give the base case. Here are the dimensions for any number of lanes and any subfamily of directions, including all top caps.

Let W=F₂^n, k≥2, and let A be a nonempty marked subset of F₂^k\{0}. The punctured support is S={a⊗x:a∈A,x∈W\{0}} inside W^k. These pairs label S bijectively. Consider scalar functions supported on S (hence pinned to zero at the origin), of Boolean degree ≤D. Write h=kn−D−1. For h≥0 let U_h⊆F₂^A be the span of the nonconstant squarefree monomials of degree ≤h in the lane coordinate a, evaluated on A. Put u_h=dim U_h, ε_h=0 if the constant function 1 belongs to U_h and 1 otherwise. For an odd diagonal clock G acting linearly on x, let o be the number of its orbits on W\{0} and e_h the invariant dimension of degree-≤h polynomials on W with value zero at x=0. For no clock set o=2^n−1 and e_h=Σ_(i=1)^h binomial(n,i) when h<n.

The dimension of invariant supported functions is exactly

    |A| o                                      if h<0,
    |A| o − 1 − u_h e_h                        if 0≤h<n,
    (|A|−u_h) o − ε_h                           if h≥n.

No ambient evaluation matrix is needed. Only the small direction evaluation rank u_h and the one-lane clock series are needed. For all 2^k−1 directions, u_h=Σ_(1≤i≤min(h,k)) binomial(k,i), and ε_h=1 precisely for h<k. The same formula works for an arbitrary A without replacing its direction rank by cardinality.

## Proof: the two polynomial degrees join by maximum

On F₂^(kn), a function has degree ≤D exactly when it pairs to zero with every monomial of degree ≤h by the sum of pointwise products over the field. Indeed any product of total degree ≤kn−1 omits a variable and sums to zero. Dimension binomial symmetry gives the converse. For supported functions these tests can be restricted to S.

Each ambient monomial is specified by occupied entries of a k×n zero-one matrix. Let J be the set of its nonempty rows and T the set of its nonempty columns. Substitution x_(ij)=a_i x_j restricts the monomial to a_J x_T. Conversely for any nonempty J,T, one can realize exactly J and T with max(|J|,|T|) entries: match each member of the smaller shore to a different member of the larger, then attach the remaining larger-shore members to any smaller-shore member. Fewer entries cannot cover the larger shore. This proves that the restricted test space is

    <1⊗1> + U_h ⊗ E_h,

where E_h is the restriction, to punctured W, of the degree-≤h polynomials vanishing at x=0. The overlap of the two summands, not their coupling in the ambient matrix, supplies the only correction.

For h<n, puncturing is injective on degree-≤h polynomials (an isolated origin indicator has degree n) and E_h excludes the punctured constant. For h≥n, E_h is the whole punctured function space and the extra constant contributes ε_h. Odd group order makes invariants exact via group averaging, so the rank on invariant profiles is the dimension of the invariant restricted tests. More explicitly the product pairing on fixed vectors of the full point space is perfect, since each orbit has odd cardinality; exactness then allows the same annihilator calculation in the invariant subspace. The clock acts trivially on U_h, so no mixed clock overhead appears. This proves all three cases.

For A=F₂^k\{0}, all monomials without a constant term extend uniquely by zero to a=0, and are independent on puncturing; the unique zero-extended constant is 1+δ_0, of degree k. For the full support and no clock, the first nonzero degree is kn−max(n,k) for n,k≥2. If the factors have unequal size, this first piece has dimension 2^min(n,k)−2; if n=k it has dimension 2^(n+1)−4. The symmetry exchanges the two rank-one factors; a single-seam construction alone misses the lower first degree when k>n. Already with n=2 and k=3, degree 3 suffices, although one seam first admits a nonzero supported function at degree 4.

## Finite controls and an archive dictionary

For three lanes and the F₃₂ quotient W of dimension four, the clock on punctured W has three orbits of length five. The invariant scalar dimensions at D=8,9,10,11,12 are 6,8,20,20,21, versus 6,44,92,104,105 without the clock. I checked both using binary evaluation ranks: with clock, test each ambient monomial against an orbit sum of points in each seam. Unsymmetrized checks also give (2,14,20,21) at caps 3–6 for (n,k)=(2,3), and (12,39,48,49) at caps 6–9 for (3,3).

This is a rank-one binary matrix dictionary: a named seam selects the nonzero row mask, and the same punctured x supplies the nonzero column mask. It complements the [old matrix/tournament preservation ledger](https://github.com/eliottcassidy2000/math/blob/2974647265972c110537f9f41f4732b37b8cb35c/00-navigation/METAGRAPH-PRESERVATION-AVENUES-2026-07-14.md): endpoint masks survive the product parameterization, whereas multiple ways to cover the same two shores restrict to the same monomial. The preserved quantity is the two mask ranks and a single constant test, not the original matrix incidence pattern. This is a supported-polynomial dimension result; it does not assert which general repair changes can be made on the seams, or anything about integral descent.
