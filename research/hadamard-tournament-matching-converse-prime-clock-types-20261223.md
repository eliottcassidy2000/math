# Matching-converse charts: commuting and inverted prime clocks

23 Dec 2026. Extends [Shannon's self-converse Burnside correction](https://github.com/eliottcassidy2000/math/commit/9097c20c435c10183be6a2f4e4bc5048fbcc216c) from unmarked cycle counts to the distinct automorphism clocks that can live behind the dominant matching chart. In particular, an inverted clock can be invisible in the noninvolutive-antiautomorphism correction. All statements below concern explicit marked occurrences, not an unproved classification of every automorphism of a random self-converse class.

Fix n=2m+eta (eta=0 or1) and a particular reversing matching involution s with m pairs, and one fixed vertex if eta=1. Choose a uniform labelled tournament reversed by s, among 2^(m²+eta*m). For an odd prime p write h=(p-1)/2.

## I. A fixed-centered p-cycle (odd n only)

Choose h matching pairs and the unique fixed vertex. A regular cyclic prime subgroup C_p on these p sites normalized by s must have s act by inversion. There are
    binom(m,h) * 2^h h!/(p-1)
such marked subgroups: identify the fixed vertex with 0 in F_p, assign the h pairs to ± nonzero addresses in 2^h h! ways and quotient by the p-1 scalar choices (all generators describe the same cyclic subgroup).

For any such marked group the exact probability of invariance is
    2^(-2hm+h²).
Indeed the internal reversing matching chart has h²+h independent bits, and the cyclic Cayley tournament has exactly h binary opposite-pair choices. Each exterior matching pair contributes p bits before cyclic invariance and one bit after; this costs p-1=2h per pair. Internal loss h² and exterior loss 2h(m-h) give the formula.

For p=3 there are m such subgroups and the events are disjoint. Distinct supports share the unique fixed vertex; two 3-cycles meeting on exactly that vertex generate an even-order subgroup. More explicitly, conjugating one 3-cycle by the other produces a 3-cycle sharing two vertices with the original, and two such cycles generate A4, which has an involution. A tournament automorphism cannot be a nonidentity involution, since every transposed pair would reverse its own arc. Thus the probability of a fixed-centered three-clock is EXACTLY m*2^(-2m+1). It lies far above the order m³2^-4m noninvolutive six-cycle correction but does not itself create a noninvolutive reversing permutation.

## II. Two paired p-cycles: commuting versus inverted

Choose p matching pairs (m>=p), split them into A and s(A) with one vertex of each pair on each shore, up to exchanging shores. Choose a cyclic regular C_p action on A. There are
    C=binom(m,p) 2^(p-1)(p-2)!
named paired charts. Each chart supports two distinguished diagonal groups: g on A with either sgs on the other shore (commuting), or its inverse (inverted). The same chart works for both choices after changing generators. Set
    L=(p-1)(2m-p+eta).
The exact probabilities are

    P(commuting) = 2^-L,
    P(inverted) = 2^h * 2^-L,
    P(both) = 2^-h * 2^-L.

To prove this, label A_i and s(A_i) by i in F_p so g shifts by one. All arcs within A determine the other shore, and cyclic invariance reduces p(p-1)/2 independent bits to h, loss (p-1)^2/2. The cross matrix M_ij for A_i -> s(A_j) is symmetric because s reverses arcs. Initially p(p+1)/2 bits. The commuting constraint gives M_ij=f(i-j) with f even, leaving (p+1)/2 bits. The inverted constraint gives M_ij=f(i+j), leaving p bits. Both constraints together force the cross matrix constant, leaving one bit (2 invertible modulo odd p). Thus the costs inside the 2p sites differ by exactly h in each direction. Every exterior matching pair has 2p free incident bits initially, two after either cyclic constraint, costing 2(p-1). An exterior fixed vertex costs p-1. The total is exactly L for commuting, L-h for inverted, L+h for both.

When both hold, the independent cyclic groups on the two modules act, since diagonal plus and minus generate both individual rotations. In the paired chart, conditional on at least one diagonal clock, the exact proportions are
    commute only : invert only : both = (2^h-1):(2^(2h)-1):1.
This follows on multiplying the probabilities by 2^h /2^-L. For p=3 the exact proportions are 1:3:1; the inverted-only mode is three times the commuting-only mode. Thus a single coarse count of six-name support loses the actual sign of the operation.

## III. Exact connection to Burnside's 2p-cycle chart

A commuting marked p-clock gives precisely p-1 reversing permutations s g^a (a!=0) having one 2p-cycle and all remaining pairs fixed as transpositions (and the same fixed vertex if eta=1). Conversely every reversing permutation tau of that type gives uniquely s=tau^p and its named cyclic group <tau²>; s is a matching involution. Hence, in the uniform matching chart, multiply the expected commuting subgroup count by p-1. The result is EXACTLY the relative Burnside weight of the single-2p-cycle chart:

    (p-1) C 2^-L
      = [2^(p-1)/p] (m)_p 2^(-(p-1)(2m-p+eta)).

At p=3 this is Shannon's (4/3)(m)_3 2^(-4m+6-2eta). The inverted subgroup with the same support contributes no new tau of this form, since (s g)^2=1. The fixed-centered inverted subgroup at odd n is even earlier in the marked symmetry clock, so the first noninvolutive correction is emphatically NOT the first possible automorphism occurrence.

More generally let G=Aut(T), s any reversing involution of a self-converse tournament. All reversing permutations in its coset are involutions iff G is abelian and conjugation by s acts by inversion on G. Proof: (s g)^2=1 iff sgs=g^-1. If this holds for every g, inversion must be a group automorphism, hence G is abelian; the converse is immediate. This is the exact obstruction hidden from the endpoint correction.

## Exact replay and archive links

The exponents were independently verified by a signed unordered-edge orbit solver for p=3,5,7,11, m=p,...,p+3 and eta=0,1, testing commuting, inverted, both and the odd fixed-center case: 112 exact exponent checks. Each generator imposes equality or complement of an edge bit according to its orientation sign; connected components of the resulting signed graph are the number of independent bits, provided no contradictory cycle exists.

- [Common elementary/extraspecial shear actions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/a000568-common-elementary-extraspecial-shear-prime-recursion-all-ranks.md): keep the intersection of two specified actions before forgetting the mark; the both-mode here has independent orbit clocks.
- [64 tiling Sudoku shadow](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md): paired shores share a symmetric cross bank, but different diagonal actions impose different constraints on that bank.
- [Central gluing and oriented cocharacter](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/determinant-central-gluing-parity-vs-marked-cocharacter.md): preserving the class does not preserve the orientation of its action. Inverting and commuting clocks share the same support size but different return structure.

The expectation identities are exact on marked matching charts. They do not claim that all nontrivial automorphisms have one of these supports.
