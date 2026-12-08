# Multiplier strata and blue stride cuts at Fermat addresses

The multiplier criterion itself is inherited from [Akin, Theorems 3.13–3.14](https://arxiv.org/abs/1806.11241) and [the repository's THM-4644 audit](https://github.com/eliottcassidy2000/math/commit/f76db4759fb93da0f25388cce8ceb3391ab3f828). Here the new objects are the nested cubes of paired displacement orbits, the CRT phase-lock correction, and the way the lost orientation bits split into a blue-stride reading and nonunit directions. Compare the [F₅ physical path factorization](../fermat_f5_path_factorization_20261208/README.md) and the [blue canonical cuts](https://github.com/eliottcassidy2000/math/commit/b9e10b2aed1db31280a94815e4e941eea32cb966).

## Why it is a primality test on the Fermat ladder, but not on every odd integer

A circulant tournament C(N,D) chooses one of d and −d for every nonzero antipodal pair in Z/N. A multiplier a is an automorphism fixing zero iff aD=D. Any stabilizer K has odd order (an involution in a tournament automorphism would swap the two ends of some arc). Conversely an odd-order subgroup of the units is realizable: no odd-order orbit can contain d and −d, since iteration of the would-be multiplier would have even order on that pair. Choose one orbit from each antipodal pair of orbits.

Thus all presentations are multiplier-rigid iff φ(N) is a power of 2, equivalently N is a product of distinct Fermat primes. At Fermat numbers specifically, distinct rungs are coprime; a composite rung has no Fermat-prime divisor. Hence this becomes the precise equivalence “Fermat number is prime iff every circulant on it is multiplier-rigid”. At prime rungs it is even true for all zero-fixing automorphisms: [Burnside's prime-degree theorem](https://arxiv.org/abs/math/0310200) puts the automorphism group inside the affine group, since it cannot be doubly transitive. This does not assert that every automorphism of a general composite circulant is affine. Also, every circulant has the affine anti-automorphisms x→b−x; the anti-multipliers are exactly −K, not further automorphisms.

## Paired-orbit cubes and their inclusions

For each divisor d>1 of N, the displacements of additive order d identify with the units mod d. On that stratum the reduction K_d of K acts freely. Thus the space of presentations with at least K symmetry is a cube of dimension

    r(K) = (1/2) ∑_(d|N,d>1) φ(d)/|K_d|.

One edge reverses an entire pair of K-orbits. For K≤L each L-coordinate corresponds to a bundle of K-coordinates: expanding one large symmetry-respecting flip gives a specified simultaneous flip of the smaller orbits, with an optional sign relabeling depending on chosen representatives. These cubes form a nested resolution system, not necessarily a subgraph of the repository's literal blue/black metagraph. In particular the adjacency rule here is different from flipping the off-path contacts in a marked tiling.

Every subgroup K of the odd Hall subgroup Uodd occurs as an **exact** multiplier stabilizer. On the unit stratum write U=U₂×Uodd. Start with a sign on U₂ selecting one element of each ± pair, independent of the odd coordinate. In one chosen positive U₂ fibre reverse precisely the K coset of the identity in Uodd; reverse its negatives in the opposite U₂ fibre. The unique exceptional coset forces the odd stabilizer on units to equal K. Fill nonunit strata by any K-invariant choices. Even-order stabilizers remain impossible, so the global multiplier group is exactly K. This is existence of an exact stratum; its cardinality follows by downward subtraction (subgroup-lattice Möbius inversion) from 2^r(K). Burnside similarly gives the **affine** count φ(N)^(-1)∑_{a of odd order} 2^r(<a>), not an unlabeled count on arbitrary composite orders.

## CRT: independent replicas vs phase-locked replicas

For coprime m,n and independent CRT subgroup K×L,

    2r(K×L)+1 = (2r(K)+1)(2r(L)+1).

The added 1 is the zero-displacement orbit; tensor the full orbit sets, then remove zero and pair negatives. For a subgroup H with coupled projections, on the product of strata of additive orders d|m, e|n, each pair of projected orbits splits into

    |H_d|·|H_e| / |im(H→U(d)×U(e))|

orbits. This index counts the relative phase not determined by the two projected motions. For example 7 and 13 each have an order-three multiplier. Independent C₃×C₃ on Z/91 gives 7 orientation bits; using only the diagonal C₃ gives 15. The unit–unit stratum splits into three relative phases; the zero-coordinate strata do not split. This is an exact version of the distinction between replicating a local symmetry in two blocks and coupling their clocks. More coupling between the clocks can mean **more** orientation choices, because there are fewer joint symmetry moves.

## The blue stride count sees exactly the unit directions

For every unit s∈D, the constant-step path a,a+s,…,a+(N−1)s is Hamiltonian. It is blue in the fixed-path convention: the affine anti-automorphism x→2a+(N−1)s−x reverses its positions. Two such marked paths can be identified by an automorphism only if it maps vertex i in the first ordering to vertex i in the second. Since s is a unit, all vertices are listed, so the map is necessarily affine, with multiplier t/s. Consequently the exact number of these blue tilings in the class is

    B_stride = φ(N)/(2|K|).

This remains true at composite orders even if nonaffine automorphisms exist. Other blue tilings may exist. The difference r(K)−B_stride counts the nonunit paired orbit bits; those bits cannot affect the set of literal directed constant-unit-stride paths while unit choices are kept fixed. They may change the content of their tilings and the rest of the spectrum.

For F₅=641·6700417 the odd Hall subgroup is C₅×C₅₂₃₄₇ of order 261735. In the maximally symmetric stratum the two address factors each have 129 orbits including zero. Thus

    paired-orbit cube dimension = (129²−1)/2 = 8320;
    arithmetic blue stride tilings = 128²/2 = 8192;
    nonunit orientation bits = 64+64 = 128.

All presentations in this stratum have exactly that multiplier stabilizer. Their affine orbits have size 2¹⁴, leaving exactly 2^8306 affine classes in the stratum. At prime Fermat rungs there is no nonunit shelf and no nontrivial multiplier bundle. The new branching at the composite rung is along two separate axis strata and their joint displacement stratum.

## What this symmetry forces in paths, and what it cannot force

Translations and multipliers give an affine automorphism group of order N|K|. It acts freely on directed Hamiltonian paths (a fixed ordered spanning list fixes every vertex), so N|K| divides H(T). The constant unit strides give Nφ(N)/2 paths even without any multiplier. When B_stride is even, Rédei's oddness adds at least one nonstride affine orbit. At maximal F₅ symmetry this gives divisibility by 1,124,143,265,480,295 and H/(N|K|)≥8193. The previous seam's count F₅ is not a count on these F₅ cyclic addresses. More generally for N≥5 the stride bound alone rules out H=N on N cyclic vertices.

This supplies a metagraph research question with named coordinates: compare the quotient that records unit-stride blue sheets to the full orbit-flip cube. Changing nonunit bits moves among physical presentations without changing those stride addresses; tracking how such moves change actual blue/black wiring and higher path-cover readings would measure the information that the stride projection loses. No claim that the cube is the full metagraph, or that the Fermat ladder now has a proved final prime.

The replay checks toy exact stabilizers, the 7×13 phase lock, and the F₅ dimensions and path divisibility constants.
