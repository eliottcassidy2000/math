# Pass 154/223 — all Young-functor Smith ladders for the primitive Ducci inverse

Manifest 000139, title only. Independent extension of the [prime-good partition theorem](https://github.com/eliottcassidy2000/math/commit/52c85599b05fe015dec7c15113f316464339aea0).

Let L be the integral d-dimensional forward linear map in the fixed maximal odd Ducci chamber (d even>=4), with characteristic polynomial f_d(1+X). Write k=d−1 and H=k L^−1, the integral primitive inverse. Our claims hold for any integral L with that characteristic polynomial. No choice of the order lattice beyond integrality is required.

## Exact invariant factors of every iterate
For every T>=1,
Smith(H^T)=diag(1,k^T,...,k^T).
At p|k the characteristic polynomial of L has exactly one zero root mod p, simple since f'_d(1)=1 mod p. Hensel and the coprime-factor projector split the lattice over Z_p into a rank-one block and a rank-(d−1) complement. The first L eigenvalue has valuation v_p(k) (det L=±k, other block invertible); the other block is unimodular. Thus H is a unit on the first block and k times a unimodular matrix on the second. Its Tth iterate has one unit invariant factor and d−1 factors of valuation T v_p(k). At p not dividing k every factor is a unit. Combining local Smith lists gives the result.

## Functor law for any integral homogeneous polynomial representation
Let rho of degree m be a polynomial representation of the matrix monoid on a free integral lattice with split weight decomposition for diagonal matrices. Write a for the number of copies of the first diagonal character in a weight and c_a for the multiplicity of such weights; put A=max{a:c_a>0}. In a weight basis rho(diag(1,k^T,...,k^T)) has values k^(T(m−a)). By functoriality the left/right unimodular Smith coordinate changes for H^T stay unimodular after rho. Therefore the primitive normalized rho(H^T)/k^(T(m−A)) is integral and has Smith invariant factors
k^(T(A−a)) repeated c_a times.
Divisibility and the equality of the common factor follow locally at every prime. The normalized map is the Tth power of rho(H)/k^(m−A), since scalar division commutes with composition.

For the Schur module of a partition lambda with <=d parts, its integral semistandard tableau weight basis has degree m=|lambda|. The max count of 1 is lambda_1 (at most once per column, attained by filling row i with i); min count is lambda_d (forced in every full-height column, attainable by filling column of height h with d−h+1,...,d). The number c_a of tableaux with a ones is
sum_{nu interlaces lambda, |nu|=m−a} s_nu(1^(d−1)).
Indeed by symmetry count copies of d instead, remove them from the horizontal strip lambda/nu, and fill the remainder with letters 1,...,d−1. This is the standard Schur branching rule. Hence the full Smith ladder depends on a Young-diagram interlacing recursion, not on the entries of L. This uses the usual integral Schur module weight basis; the general representation theorem above does not depend on that specific construction.

Examples:
- Wedge^r: divide by k^((r−1)T). Exactly C(d−1,r−1) unit factors and C(d−1,r) factors k^T.
- Sym^m: no division needed. For j=0,...,m, exponent jT with multiplicity C(d+j−2,j).
- Tensor power m: no division. Exponent jT has multiplicity C(m,j)(d−1)^j.
In particular for d=4 and exterior degree 2, 3 unit +3 k^T factors; for d=6 and exterior degree 3, 10+10. These are exact primitive two-shore seam budgets.

## Eigenvalue distinctness from one local mark
The d distinct shifted roots lambda_i=beta_i−1 are multiplicatively independent in the sense that product lambda_i^a_i=1 for integers a_i implies every a_i=0. For each i, choose a p|k and an embedding of the splitting field sending lambda_i to the unique root with nonzero valuation. Applying that valuation to the relation gives a_i v_p(k)=0. More generally a product is rational only if all a_i are equal, by applying the same argument to each conjugate. Hence eigenproducts in exterior/symmetric powers are distinguished exactly by their exponent vectors; same exponents in Schur weight spaces are the only multiplicity source. This gives the marked arithmetic tower a clean tensor-weight dictionary, without any appeal to random eigenvalues.

Archive roots: [primewise exterior Smith sorting](https://github.com/eliottcassidy2000/math/commit/a96657a901d1ba82c54713708118d83c6b74478a), [heap/tournament/Young tableau staircase](https://github.com/eliottcassidy2000/math/commit/81f440047ab0a3c00153df49bf84730f2c06d728), [weighted Newton polygon tournament module moves](https://github.com/eliottcassidy2000/math/commit/e6926ed81c3a442c463b0f0a62ae85da5a754bfe). Peer Hadamard's ternary face-complex uses marked subset dimension as the fresh register; here actual weight multiplicities give exact Smith factors. Next derive multi-axis Young-functor prime collisions and arithmetic gluing.
