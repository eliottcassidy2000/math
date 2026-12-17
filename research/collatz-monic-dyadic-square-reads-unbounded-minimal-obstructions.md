# Arbitrarily large minimal obstructions for monic dyadic square reads

The [exact two-read formula](https://github.com/eliottcassidy2000/math/blob/99c08cae5db8c7103afe5b9ac1ea04f6ae36d12f/research/hardy-collatz-two-dyadic-square-reads-constant-case-density.md) invites the question whether a fixed size of joint check can certify simultaneous passage. No, even for monic affine forms on the full disk Z₂. In the [older mixed-rail obstruction](https://github.com/eliottcassidy2000/math/blob/1483892ca78334fffc98d8d787bedf21b0e1d962/research/fermat-mixed-rail-unbounded-local-square-helly-number.md) one uses an odd prime, quadratic rails and selectable phases. Here the prime is fixed, all slopes are 1, and the deleted-read densities are explicit.

For n≥1, test that each of the following n+2 values is square in Z₂:

    A: x
    B_i: x+2^(4i)      (0≤i<n)
    C: x−2^(4n−1).

A nonzero value is square precisely when its valuation is even and its odd unit is 1 mod 8. Interpret zero as square; omitting it would leave all densities unchanged and all private witnesses below are nonzero on the retained tests.

## No common witness and exact release sizes

With A and C retained, x cannot be zero, and v₂(x) is even and below 4n−1. Thus its valuation is exactly one of 4i or 4i+2. On the A-square shell v₂(x)=4i, every test except B_i passes: B_i has odd valuation 4i+1. On the A-square shell v₂(x)=4i+2 with i<n−1, exactly B_i and B_(i+1) fail: the odd unit in each is 5 mod 8. For the last shell C fails as well as B_(n−1), so that shell is absent when C is retained. All other tests are unaffected by shifts of at least three bits relative to the smaller valuation. Consequently if J is the set of omitted B tests while A,C are retained, the exact joint density is

    sum_(i in J) 2^(−4i−3) + sum_(i,i+1 both in J) 2^(−4i−5).

In particular all tests together fail, and removing B_i alone releases one full residue class x=2^(4i) mod 2^(4i+3), of density 2^(−4i−3), with private integer witness 2^(4i).

If C alone is deleted, all remaining tests pass exactly on squares x of valuation ≥4n, including zero. Their density is 2^(−4n)/6, witnessed by 2^(4n).

If A alone is deleted, write R=2^(4n−1). For v₂(x)>v₂(R) the C test fails. For v₂(x)<v₂(R) it requires even valuation, and at v₂(x)=4i it imposes unit 1 mod 8 so B_i fails. At v₂(x)=4i+2, B_i fails for *any odd unit* of x. The only remaining valuation is v₂(x)=v₂(R); all B tests then pass and C passes precisely on x=R plus a square divisible by 2^(4n). Again the density is 2^(−4n)/6. A private integer witness is R+2^(4n+2).

Thus the empty intersection is minimal, and every proper subfamily has positive Haar measure. The displayed private witnesses are positive integers with every retained test positive and square in Z₂; this does not mean those values are ordinary integer squares, or that the bank occurs on one prescribed Collatz tape. Translating the seed by R turns all constant terms nonnegative without changing the intersection obstruction. Scaling both the seed and constants by a square power of 2 puts the example inside an arbitrarily small marked disk.

## Archive transfers

The [Fermat rail minimal-order cuts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-wider-rail-exact-helly-row-certificate.md) suggest a private surviving route for each deletion; here each route is a positive-measure valuation shell. The [Bott joint free-gluing test](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/bott-free-pairwise-helly-and-first-nonfree-hole.md) gives a real pairwise-to-global theorem because of its polar-form structure; fixed-prime dyadic square reads have no bounded analogue in this unrestricted affine class. The [Gilbreath Pascal-cut square weights](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-pascal-cut-joint-dyadic-square-weights.md) motivate weighting the same dyadic address rather than multiplying marginals; here the adjacency term is the exact correction for omitting two consecutive filters.
