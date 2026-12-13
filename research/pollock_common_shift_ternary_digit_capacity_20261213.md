# Common shifts can preserve or erase a ternary digit in Pollock templates

**Proved, local.** Fix a common integral shift x to all indices and take a signed integer linear combination F(x) of centered tetrahedral terms T(x+b)=(x+b)((x+b)^2−1)/6 and octahedral terms O(x+b)=(2(x+b)^3+(x+b))/3. A positive Pollock template is a special case. On each fixed low ternary branch x=r+3u there is an exact coefficient test for bijective lifting at every depth. It differentiates templates of the very same size. This concerns 3-adic congruences, not positive integer height or the unrestricted Pollock conjectures.

**Atlas inputs.** The [mixed simplex shared-index obstruction](https://github.com/eliottcassidy2000/abstract-structures/commit/ccb0d39f4fa904433c63248c8e70689546c7afbb) and the [single-index simplex lifting lemma](https://github.com/eliottcassidy2000/abstract-structures/commit/d5753dd551a7f7c985ea2cb86c5c8988bb6ac143) distinguish a fixed digit from independently chosen index values. Here the synchronization is across shifted arguments of a single-variable cubic, not the vector of simplex ranks.

## Exact test

Write 6F(x)=A x³+3B x²+C x+D. For a term with shift b and weight e, use (a,c)=(1,−1) for T and (4,2) for O. Its contributions to (A,B,C) are e(a,ab,3ab²+c). Expanding the common shift gives
$$
 2(F(r+3u)-F(r))=L u+9(Ar+B)u^2+9Au^3,
 qquad L=3Ar^2+6Br+C.
$$
Discard the constant branch case when all three coefficients are zero. Let h be the minimum 3-adic valuation of those three coefficients and let l,b_2,c_3 be their reductions modulo 3 after dividing by 3^h. Then the normalized map u↦2(F(r+3u)−F(r))/3^h is a bijection at every modulus 3^j **if and only if**
$$
 b_2=0,\qquad l+c_3\ne0,\qquad l\ne0 \quad\text{in }\mathbb F_3.
$$
Modulo 3 the map is (l+c_3)u+b_2u². A nonzero quadratic coefficient prevents injectivity, and otherwise the linear coefficient must be nonzero. At the next digit the derivative reduces to l when b_2=0. If l=0, all three lifts of a given input mod 3 have the same image mod 9. If l≠0, Taylor expansion gives a unique next digit at every step. This proves necessity and sufficiency. The normalization uses coefficient content, so a failure can mean an even narrower image than the displayed coset, not failure of all possible renormalizations.

If the number of terms counted with signs is nonzero mod 3, then L≡C≡−Σe mod 3 and h=0; every branch is bijective at every depth. In particular **five** positive summands, even with a shared shift and arbitrary fixed offsets and types, have no 3-adic coverage obstruction. They can have large ordinary gaps: as x grows in a single progression their sum is a cubic with positive leading coefficient and consecutive gaps of order x². Full local range here emphatically does not give a global positive-integer representation.

## Three, nine, and twenty-seven are not a branch law by themselves

On the branch x=3u, the template with 3^j copies of the *same* T(x) gives 3^j T(3u). It loses exactly j initial output digits, and after that is bijective. The same count of terms with a different offset can be singular: 2T(3u)+T(3u+1)=9u²(1+3u)/2. After the two forced initial digits, the next digit only takes values 0 and 2, never 1. Multiplying this template by 3 or 9 gives the same missing-digit witness at nine or twenty-seven summands, respectively.

This is the precise feature a comparison with an inverse Collatz clock must carry: the actual offset-induced branch map, not its nominal number of addresses. The equal-count templates differ even before positivity/height questions. Here repeating terms is allowed; no claim is made about distinct-index representation.

**Exact control:** the coefficient test agrees with direct enumeration modulo 27 for all 729 triples of linear, quadratic and cubic coefficients modulo 9; the proof applies at all depths.
