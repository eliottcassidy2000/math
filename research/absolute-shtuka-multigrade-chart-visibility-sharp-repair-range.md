# Sharp repair ambiguity after retaining every r-grade chart

Start from the [coupling-code formula](https://github.com/eliottcassidy2000/math/blob/d1ecc26bc213dcd2f22b8d783510bf2520891b3f/research/riemann-absolute-shtuka-multigrade-equivariant-lattice-repair-codes.md). Fix m rational grades and identifications of their projection quotients with the additive group of a field of size q=p^s. Record **every named projection** of the coupling subgroup C onto at most r grades, with its uniform marginal law as well as its image. Suppose all r-grade projections are full.

Then the shrink index lies in [q^r,q^(m-1)] and the enlarge index lies in [q,q^(m-r)]. For q>=m every pair

    (q^k, q^(m-k)),  r <= k <= m-1,

is compatible with exactly the same recorded charts and transports; in particular both endpoints are achieved and the worst ambiguity factor in either cost is q^(m-1-r). For any prime, including the small primes, take s large enough that p^s>=m. For elementary scalar grades over a smaller field the lower bound still holds, but attaining q^r requires a code of that size with every r-coordinate projection bijective; no universal small-field attainment is asserted.

## Proof

The coupling subgroup contains no nonzero word supported on just one grade. Projecting away one grade is therefore injective, giving the upper bound on its order; any of the full r-grade charts supplies the lower bound. The two exact indices multiply to q^m.

Choose m distinct named points a_i in the field of size q. For each k in the stated range, let C_k consist of the evaluation words (f(a_i)) for polynomials of degree less than k. On any at most r coordinates, interpolation makes the projection onto, and every image word has the same number of preimages. Hence all recorded charts are identical, even as probability measures. Any nonzero polynomial gives a word of weight at least m-k+1>=2, so no C_k has a forbidden one-grade word. This is an ordinary algebraic code used to distinguish mathematical observations; no computational hardness is involved.

To realize the codes by the **same integral named transports**, identify each field alphabet additively with F_p^s and give each rational grade s copies of a two-dimensional coordinate plane. Start with their standard Z-lattice and place the field symbol in the first coordinate of each copy, with denominator p. The preimage of C_k in the projected lattice is Lambda_k. On grade i act by s copies of U=[[1+p^2,p],[p,1]], using the identity on other grades. This has determinant one and is identity modulo p, so both it and its inverse preserve each Lambda_k. If f_U is the characteristic polynomial of U, the operator I-f_U(T_i)/f_U(1) is the rational projector to grade i: f_U(1)=-p^2, f_U(U)=0, and the other grades carry the identity. Thus any subspace invariant under all named transports respects the grade projectors; in particular the invariant rational splitting adapted to the prefix flag is unique for all k. The index calculation applies to the actual optimum, not merely to repairs respecting one arbitrarily chosen complement.

In fact, one named deletion chart retaining m-1 grades suffices to recover the order and the abstract group of C, since deleting that coordinate is injective. It need not recover the full embedded code. This separates the budget for reading the two repair indices from the budget for reconstructing the coupling itself. Unlike proper charts that cannot extend to a full numerical law, the small charts here all have multiple valid full laws, with different actual integral repair costs. This result is for ordinary equivariant lattices, not arithmetic Frobenius.
