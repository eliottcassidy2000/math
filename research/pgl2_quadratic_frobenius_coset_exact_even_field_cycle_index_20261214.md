# An exact quadratic Frobenius coset cycle index in every even field

Let q be any power of 2, G=PGL₂(F_(q²)), and σ:x↦x^q on the projective line of q²+1 points. The following gives the entire Gσ cycle census. Each displayed row denotes a conjugacy class under G, with one row per indicated φ(d)/2 parameter. Superscripts on a cycle length indicate its multiplicity. The last column is the probability of any *one* such class for a uniformly sampled coset element.

| Type | Orders d and number of classes | Cycle shape | Weight per class |
|---|---|---|---|
| σ | one | 1^(q+1) 2^((q²−q)/2) | 1/[q(q²−1)] |
| translated σ | one | 1 4^(q²/4) | 1/q |
| split torus | d>1 dividing q−1, φ(d)/2 | 1² d^((q−1)/d) (2d)^((q²−q)/(2d)) | 1/(q−1) |
| nonsplit torus | d>1 dividing q+1, φ(d)/2 | 2 d^((q+1)/d) (2d)^((q²−q−2)/(2d)) | 1/(q+1) |

Replace each cycle of length j by a factor (1+t^j), then sum with these class weights. The coefficient of t^s is the number of projective s-subset classes fixed by quadratic Frobenius. This strengthens the [F16 replay](https://github.com/eliottcassidy2000/abstract-structures/blob/bee20fdc922602f497a8fcbe9da146d2be28f73a/cards/marked-ray-escape/frobenius-orbit-census.md) by proving its entire cycle census without enumerating any subsets or projective transformations. It does not assert further five-phase aliases.

## Proof by class representatives and exhaustion

The centralizer of σ in G is the F_q projective group (normalize a nonzero matrix entry to one and descend the others), order q(q²−1). Its point action is field conjugation, giving the first row.

Choose a∈F_(q²) with a+a^q=1, and put τ(x)=x^q+a. The trace map is nonzero with image F_q, so such a exists. Then τ² is x↦x+1. Every G element commuting with τ must commute with translation by 1, hence fix its unique fixed point ∞ and be affine; the slope must be 1 to commute with that translation. Such a translation by b commutes with τ precisely if b∈F_q, so the centralizer has size q. No finite point has period dividing 2 under τ; all finite points have period 4.

For the last two rows take g∈PGL₂(F_q) in a split or nonsplit torus, of order d>1, and consider gσ. Split representatives are diagonal with eigenvalue ratio in F_q*, and nonsplit representatives come from multiplication by elements of F_(q²)*, acting on the F_q-plane modulo scalar F_q*, giving a cyclic torus of order q+1. Up to inversion there are φ(d)/2 ratios of order d in the relevant torus. Because (gσ)²=g² and d is odd, centralizing gσ entails centralizing g. The latter centralizer consists of maps fixing both eigenlines individually (swapping them would invert g). Commuting also with σ restricts to the F_q points of that centralizer, exactly the chosen torus, of size q−1 or q+1. Consequently every such candidate class has the listed weight. Two candidates of the same row and d with noninverse ratios cannot be conjugate, since conjugacy of their squares preserves the squared ratio up to inversion and squaring is bijective on odd roots. Nonidentity split and nonsplit orders do not overlap because gcd(q−1,q+1)=1.

The two eigenpoints are fixed by g, and σ respectively fixes or swaps them according to whether the torus splits over F_q. All other points have g²-period d; thus their period under gσ is either d or 2d. Since (gσ)^d=σ, the number outside the eigenpoints with period d is exactly the number of F_q points minus the rational eigenpoints. This gives the displayed cycle shapes. Finally the weights sum to

    1/[q(q²−1)] + 1/q + (q−2)/[2(q−1)] + q/[2(q+1)] = 1.

Thus the representatives exhaust the coset. The coset Burnside coefficient argument in the F16 card identifies its average with Frobenius-stable projective classes. At q=4 the four cycle multiplicities are respectively 68,1020,1360,1632, exactly the replay.

## Archive transfers

- [The 144-point integral permutation alias](https://github.com/eliottcassidy2000/math/commit/4ebc3fda818ebfdfdf8fbcc23b2f7eb3773a9878) separates individual fixed marks from a jointly named comparison. Here the ordinary Burnside count and twisted count are distinct records.
- [Order-nine Hamilton-cycle and Smith census](https://github.com/eliottcassidy2000/math/commit/03c05b476204441532af4f32ee9fc64d4b85668b) separates having a unique cycle from the finer integral type. Here representative order likewise does not determine its fixed-subset polynomial until the eigenpoints are marked.
- [Quartic Jacobian normal-strip audit](https://github.com/eliottcassidy2000/math/commit/94559fd4d21eb6d8dc8173716fe8ff47817e19b1) distinguishes its generic elimination from the branch where a governing coefficient is zero. The corresponding caution here is to handle translation separately from the two semisimple tori.
