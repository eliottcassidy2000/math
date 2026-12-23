# 000198: Common-core leading forms have exact rank and bias

Cyclic traversal 10/223. Source [Affine extractors with negligible error](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000198-affine-extractors-negligible-error), abstract, introduction, one-slice/imaginary slice and exterior multiplication leading-form rank argument read. Standalone Boolean geometry; no extractor design, attack or Lean build.

Let Q(y) be a nonzero homogeneous multilinear quadratic over F2, polar rank 2r, on m variables. Let P=(x1...xk)Q(y), k>=1, with x variables disjoint from y. Among all Boolean polynomials f having leading form P (arbitrary lower-degree terms), the exact maximum absolute bias is
    1 - 2^(-k)(1-2^(-r)).
For k=1 there are precisely 2^(2r+2) lower-degree perturbations attaining this maximum, independent of the radical dimension m-2r.

## Exact exterior rank
The source's normalized leading multiplication rank rho(P) gives bias<=1-2rho(P). In the square-zero algebra, a linear change of y puts Q into sum of r disjoint pair monomials. The radical variables tensor with identity, and the differential of wedge by Q is tensor sum of r copies of multiplication by the two-variable monomial. Each pair has dimension4, rank1, homology dimension2. Over a field the homology of the tensor complex is the tensor product of homologies (or decompose each differential into an acyclic 2-block and two one-dimensional zero blocks). Hence the rank of multiplication by Q on 2^m coefficients is 2^(m-1)(1-2^(-r)). Multiplication by the k-variable full monomial has rank1 on its 2^k-dimensional factor, so
    rho(P)=2^(-k-1)(1-2^(-r)).
The rank bound is attained: in symplectic coordinates use f=(product x_i) sum_j y_(2j-1)y_(2j). Outside the all-ones core f=0; on the core its signed mean is 2^(-r). Transforming back introduces only lower-degree Boolean terms, so the leading form remains P. This gives the exact all-k result (including any graph quadratic Q after computing its actual polar rank).

## Number of extremizers for one shared bit
Write f=xQ(y)+A(y)+x l(y)+c x, A degree<=2, l homogeneous linear, c a bit. Let B be the alternating polar matrix of A and C that of Q. The two x slices have polar ranks 2a,2b for B and B+C, with a+b>=r by matrix rank subadditivity. Their absolute signed means are at most 2^(-a),2^(-b); their average is at most (1+2^(-r))/2 by convexity and a+b>=r. Equality forces (a,b)=(0,r) or (r,0), since r>0. In each case the rank-zero slice must be constant (two choices) and the nonzero-rank slice must have its affine term compatible with the radical (2^(2r) choices) with the remaining additive constant chosen to match the signs (one choice). Each choice determines a unique f. The two cases are disjoint, giving 2^(2r+2) extremizers, no dependence on unused directions.

Examples shared-bit star of triangles: r=1 gives bias3/4 and 16 extremizers, r=2 gives 5/8 and 64 extremizers, r=3 gives 9/16 and 256 extremizers. Disjoint cubic monomials instead have bias 9/16 already at two monomials (source read-once formula and peer's two-cubic seam theorem). Thus sharing one core coordinate changes the rank law, even when monomial counts agree. For Q the complete graph quadratic on m coordinates, r=floor(m/2); its star bias tends to 1/2, not zero, despite increasing triangle count. This exactly identifies loss of independence on the common-core hypergraph.

Independent Gray-code full truth-table replay across every lower-degree perturbation for (m,r)=(2,1),(3,1),(4,1),(4,2): 133,248 total polynomials, extrema respectively 3/4,3/4,3/4,5/8 with 16,16,16,64 maximizers.

## Archive links
- [Actual tournament triangle parity spectral rank](https://github.com/eliottcassidy2000/math/blob/main/research/kaczynski-tournament-triangle-parity-spectral-cut-read-packing.md): polar rank n−1 or n−2 controls the sign of a named score cut. Here adjoining a common bit raises degree while leaving that rank as the only quadratic parameter that survives.
- [Gilbreath quadratic derivative receipts](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-gilbreath-quadratic-derivative-receipts-genuine-spill-15.md): a quadratic derivative pays support in proportion to 1−2^(-r). Our common-factor formula identifies exactly when the source's leading rank bound is attained in the full Boolean board, not the prime-gap tape.
- [December nonbacktracking quadratic reader](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/littlewood_quadratic_reader_nonbacktracking_code_20261211.md): the polar network keeps named rank-one ports; the additional common core makes all its quadratic receipts vanish on the inactive slice.
- Fermat's two-cubic seam law (198) shows rank2 and rank3 share peak bias but differ in maximizing count; here peak and exact multiplicities are both obtained in all ranks for a shared core, not a claim about arbitrary cubic sums.

Next 199.