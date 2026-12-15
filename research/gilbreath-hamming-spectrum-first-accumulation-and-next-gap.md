# The first accumulation point of Pascal Hamming work

Use the [four-rail recursion and the equality case at 4/3](https://github.com/eliottcassidy2000/math/blob/97bf0d0c31b9c8131e2da0b7721579aaa358b0a9/research/gilbreath-hamming-switch-exact-equality-and-second-gap.md), which extend the [vanishing-order cover theorem](https://github.com/eliottcassidy2000/math/blob/e0d07ab7d54bbbcd884f38d9a74421beccfcf058/research/gilbreath-switch-valuation-pointwise-optimum-and-cover-growth.md). This note is about normalized total **Hamming work** W, not the path cover cost.

**Theorem.** All values of W strictly below 43/27 are exactly
```
w_j = 3/2 - 1/(2·3^j),    j=0,1,2,...
```
They accumulate from below at 3/2, which is not a value, and there are no values in [3/2,43/27). The endpoint 43/27 is attained on the three switches 0,2,5.

After stripping translation, the highest common Pascal derivative and repeated dyadic dilation (all preserve W), reduced clusters with 1<W<43/27 are precisely the following, up to reflection:
- Three sites {0,1,2^s} or {0,1,1+2^s}, s≥1.
- A contiguous odd run of length 2^s−1 (s≥2) or 2^s+1 (s≥1).
The weights of these four families, in that order, are w_s,w_(s+1),w_(s−1),w_s. The union need not be disjoint.

## At most one noncanonical piece

The reduced cluster b has odd weight and is either a monomial or has nonzero rails f,g. By translating a site if necessary take f odd and g even. The four pieces in
```
3W(b)=W(f)+W(g)+W(f+g)+W(f+Xg)
```
are nonzero, three odd and one even. A canonical piece is X^a D^v, with W=1; an odd canonical piece is a monomial. A noncanonical piece costs at least 4/3; if it is not an equality case there, it costs at least 13/9.

If at most one piece is noncanonical, g cannot be that piece. Otherwise f and both sums are monomials, forcing g to be the two adjacent terms needed to cancel f in both sums, hence canonical. If f is exceptional, the two monomial sums imply Dg is a binomial. As g is even canonical, g must be a contiguous run of length 2^s, and f is that run with one endpoint removed or appended. Interleaving the two rails gives contiguous length 2^(s+1)−1 or 2^(s+1)+1. If one of the sums is exceptional, f is a monomial and g a canonical binomial of power-of-two spacing (because the other sum is a monomial). In the original tape the singleton is adjacent to one end of the binomial rail, giving the two three-site families. The all-canonical case is the consecutive triple, already in these families. The listed weights follow by substituting in the four-rail identity: the only noncanonical descendant, when present, is the same family at the previous scale, so the recurrence is w↦1+w/3 starting from 1 or 4/3.

## Two pieces of cost 4/3 cannot coexist with two canonical pieces

Three noncanonical pieces already give at least 5/3 for W(b). Two pieces give at least 43/27 unless both cost exactly 4/3. By the [4/3 classification](https://github.com/eliottcassidy2000/math/blob/97bf0d0c31b9c8131e2da0b7721579aaa358b0a9/research/gilbreath-hamming-switch-exact-equality-and-second-gap.md), an *odd* such piece is exactly a three-term progression of power-of-two spacing; a *binomial* such piece has spacing with odd part three. The second claim follows by dividing 1+X^(3d) by its highest factor D^d: the quotient is 1+X^d+X^(2d), and more generally an odd spacing after dilation gives a contiguous run after division by D.

**If g is canonical**, suppose first that f is the sole canonical odd piece, a monomial. Then both f+g and f+Xg must be triangles. The weight of g is two or four. If it is two, its support is {u,u+d}, d a power of two; the third locations that can complete a progression are u−d,u+2d, and u+d/2 when the last is integral. None of those completion positions differ by one, so the same monomial cannot complete both the pair and its shift. If g has weight four, deletion of one site in both its support and its translate must leave triangles, and the deleted monomial must be in the intersection. A four-site pure derivative with any intersection with its unit translate has offsets {0,1,d,d+1}, d≥2 a power of two. For d≥4 no three of these form a progression. For d=2 one must delete an endpoint, and the two endpoint sets of the consecutive four-block and its translate are disjoint.

Still with g canonical, suppose instead that f+g is the sole canonical odd piece M; reflection handles f+Xg symmetrically. Then both g+M and Dg+M must be triangles. If g is a binomial of spacing d, then for d=1 the completion sets of pairs of spacing 1 and 2 with the same start are disjoint. For d≥2, Dg has the four offsets {0,1,d,d+1}; only d=2 can leave a triangle, and the deletion endpoints 0,3 are not the completion sites of {0,2}. If g has weight four, the only way Dg can have at most four terms is that g has offsets {0,1,d,d+1}: otherwise multiplying by D doubles its weight. Its deletion must again have d=2; Dg then has offsets {0,4}, whose completion set misses the deletion endpoints 0,3. All other weights are excluded by the triangle size.

**If g costs 4/3**, two odd pieces are monomials. If f is one of them, the other monomial makes g a binomial of spacing 3d with d dyadic. The remaining odd polynomial then has an adjacent pair and a distant third point, so cannot be a triangle. If the two sums are monomials, Dg is the binomial with spacing 3d instead. Dividing by D gives a contiguous run g of length 3d; d is even because g has even weight. The odd piece f is that run with the first term removed or one term appended, so has length ≥5 and cannot be the required three terms. This exhausts the two-exception case.

Finally 1+X²+X^5 gives two canonical pieces, 1+X+X² and 1+X+X³, yielding W=(1+1+4/3+13/9)/3=43/27. The classification establishes the gap without searching arbitrary widths. This is still a model workload result, not a prime-height or static-cover gap.

[Standalone replay](https://github.com/eliottcassidy2000/math/blob/47b0df8a89d00a64d25c5b63a2281df413050f4d/04-computation/gilbreath-hamming-low-spectrum-census.js) computes W exactly by recursive rational arithmetic, checks the normal forms on 65,536 translated supports of width at most 17, and confirms the first postaccumulation example. The proof covers unbounded widths.
