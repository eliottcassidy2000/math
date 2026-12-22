# A spare central direction revives prime biregular tournaments

Extend [Euler's biregular forced-module criterion](https://github.com/eliottcassidy2000/math/blob/7b6e2c7aa235c4b18196c398ac90e5d398f6d6d4/research/euler-a000568-biregular-forced-module-criterion.md), [Riemann's common shear intersection](https://github.com/eliottcassidy2000/math/blob/edc685891a75cdb204592e03bbd4c3a3fbb60962/research/riemann-a000568-common-abelian-heisenberg-prime-tournament-intersection.md), and [the ordinary fixed-action module recursion](https://github.com/eliottcassidy2000/math/blob/a371f3a2fc86f95ef703bbd0ae7c02422137dcfa/research/hadamard-a000568-odd-regular-prime-module-recursion-order-p4.md). Biregular means invariant under both left and right multiplication. These counts keep specified actions and labels, not unmarked A000568.

Let G be an exponent-p extraspecial group with an elementary abelian central direct factor, p odd. In log coordinates G=X+Z, dim X=u even, dim Z=w≥1, commutator image the line z⊂Z, alternating form nondegenerate on X. Write E_k=2^((p^k−1)/2) for elementary total counts and A_k for its prime counts. Let T(u,w) denote the number of biregular boards and P(u,w) their prime count.

**Exact chart identity.** A noncentral conjugacy class is its coset modulo z; central classes are singletons. In log coordinates left difference is y−x−[x,y]/2. Whenever the projection of the difference to X is nonzero, adding a central z-shift changes no class bit. When the projection is zero, the bracket vanishes. Consequently the biregular board is literally the elementary-additive translation-invariant board on X+Z also invariant under the entire shear space Hom(X,z). This mechanism works even when u is odd as an abstract shear-board model, not then necessarily a group. Therefore
    T(u,w)=2^((p^(u+w−1)+(p−1)p^(w−1)−1)/2)
for all u≥0, w≥1. For u=0, P(0,w)=A_w.

## Two-parameter exact recurrence

The stable subspaces K under all shears are precisely those contained in Z or those containing z. Let [n choose j]_p be Gaussian binomial. By the unique smallest nontrivial strong module, P(u,w) is T(u,w) minus the following contributions (exclude the whole ambient space in every sum):

1. K⊂Z, dim k≥1, z⊂K: count [w−1 choose k−1]_p, each contributes A_k E_(u+w−k). The quotient shear vanishes.
2. K⊂Z, dim k≥1, z not contained: count p^k [w−1 choose k]_p, each contributes A_k T(u,w−k). Quotient retains the full shear, with one smaller fixed space.
3. K not contained in Z, z⊂K. Let s=dim projected K in X, k=dim(K∩Z). Count [u choose s]_p [w−1 choose k−1]_p p^(s(w−k)), each contributes P(s,k) E_(u+w−s−k). Indeed all such subspaces are graphs into Z/(K∩Z); the restricted shear space is exactly Hom(projected K,z).

This triangular recurrence needs only dimensions, but it distinguishes full conjugacy invariance from triangular shear charts. It follows from the minimal-module factorization on the additive action: inside K must be prime, and the outside quotient is arbitrary invariant. Every module through identity is a stable subspace because automorphisms fixing identity preserve the unique chain of subgroup modules. Conversely for any stable K the compatible inner and quotient boards specify an invariant lexicographic composition.

## Zero-prime wall and revival at w=2

For w=1,u≥1, every biregular board has z as a module, so P(u,1)=0. For w=2,
    P(u,2)=T(u,2)−E_1 E_(u+1)−p E_1 T(u,1)−A_2 E_u
           −Σ_(s=1..u−1) [u choose s]_p P(s,2) E_(u−s).
At u=1, the rank-one shear recursion gives
    P(1,2)=T(1,2)−2 E_1 E_2+E_1³,
the common elementary/Heisenberg marked count. At u=2 (actual group H_p×C_p), p=3: 65,536 biregular boards, 17,152 decomposable, **48,384 prime**. At p=5: 4,722,366,482,869,645,213,696 total; 18,446,744,073,826,141,696 decomposable; 4,703,919,738,795,819,072,000 prime.

Literal independent replay at p=3: generate all 30 normal proper nontrivial subgroups in F_3⁴ closed under the bracket. Orient each of 16 inverse-class pairs, and on each outside point impose equality of the bits describing its relation to every subgroup element. All 65,536 masks checked: histogram of proper subgroup module counts {0:48,384,1:16,128,3:1,024}. It agrees with the recurrence without enumerating automorphisms.

For fixed odd p, w≥2, as u→∞ the unique minimal central-line z locus dominates the nonprime fraction:
    (T(u,w)−P(u,w))/T(u,w) → 2^(−(p−1)(p^(w−1)−1)/2).
Every other type has product exponents bounded by (p^(u+w−2)+O(p^w+p²))/2 up to constants, whereas z gives E_1 E_(u+w−1); the number of subspaces is p^O((u+w)^2), negligible compared to this exponential gap. To see the exponent bound for the third type, use P(s,k)≤T(s,k), 2≤s+k≤u+w−1, and maximize p^(s+k−1)+p^(u+w−s−k) over this interval at an endpoint, plus the fixed center correction. For w=2,p=3 this limit is 1/4, versus prime fraction zero when w=1. For fixed u=2 and p→∞ the nonprime fraction tends to zero. Thus the forced-center obstruction is not stable under adjoining one extra central coordinate.

## Three archive routes

- [Two conjugacy marks recover the inner wreath group](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/erdos-tournament-wreath-two-conjugacy-marks-recover-inner-group.md) separates actual conjugacy invariants from the missing central axis. Here that extra axis changes the board family itself.
- [Oblique Heisenberg central detectors](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/05-knowledge/results/heisenberg_oblique_central_detector_dimension_20261210.md) distinguish the commutator form rank from the dimension of the center; the two numbers u,w are the exact recurrence state here.
- [Projective Paley quadratic class-function read](https://github.com/eliottcassidy2000/math/blob/98b4a50200d47444a6130bbb5a75ce82ea116aae/research/projective_paley_quadratic_class_function_universality.md) retains genuine class bits rather than elementwise order counts. Here log chart equality makes these class bits explicit on additive arrows.

This is a marked exact symmetry dictionary, not a proof of Chan–Pak or an unmarked enumeration.
