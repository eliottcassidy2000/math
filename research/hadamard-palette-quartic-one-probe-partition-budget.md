# One quartic palette probe has a sharp partition budget

[Shannon's eight-generator oracle](https://github.com/eliottcassidy2000/math/blob/7f2720e8e01e477be407ed960c4b00dcccece893/research/shannon-quartic-palette-cross-ratio-orbits-and-probe-budget.md) can select only one class per two-relator probability query. Allow more named generators but demand only *one* exact probability. The minimum number of generators is eight times an explicit partition budget.

Let R=(p−1)/2 be the number of nonharmonic classes. List the weights of all integer partitions in increasing order, with repetitions and including the empty partition, as w_1=0,w_2=1,w_3=2,w_4=2,… . Then the exact minimum number of eight-generator units is
[
 B(p)=sum_{i=1}^{R} w_i + lceil w_{R+1}/2ceil .
]
For p=3,5,7,11,13,17,19,23,29,31 the values are respectively 1,2,4,10,13,20,24,32,47,52. The probe uses two central relators and noiseless knowledge of their exact joint success probability; no sampling-efficiency claim is implied.

## Why the oracle reads partitions

Use the [Fourier pencil](https://github.com/eliottcassidy2000/math/blob/e7a0fe793998611c88f445bc6a84540eb1f14688/research/shannon-palette-twins-two-relator-pfaffian-pencil-threshold.md) of generic rank 2r on n named generators. For each irreducible quartic f, record the positive half-drop a_f of the rank at a root if that drop is nonzero. The root choice does not affect the rank by Frobenius. For any maximal-rank principal Pfaffian, the multiplicity of f in it is at least a_f. Indeed the principal submatrix itself has corank at least 2a_f there, so its determinant vanishes to order at least 2a_f by elementary divisors over the local discrete valuation ring, and the determinant is the Pfaffian squared. Consequently 4Σ_f a_f≤r≤n/2. Every such collection of drops can conversely be built at n=8Σ_f a_f: take a_f direct copies of the alternating companion pencil for each f.

For a given unknown class, only those f in its projective/Frobenius class affect the generic independent-Fourier-term baseline; dependent terms are palette-independent. Each f contributes a common positive normalization times (T^a_f−1), with T=p^(2D) and D≥4 as in the Fourier model. The harmonic class has twice that weight, since it sees four roots of each f in its ordered projective orbit, versus two for a nonharmonic class. Thus a nonharmonic code is an integer partition of its total assigned half-drop. The harmonic code is the doubled multiset of parts of its own partition. To see that distinct encoded partitions never alias, divide the normalized deviation by T−1. A part a contributes 1+T+⋯+T^(a−1); the base-T digits give the counts of parts of size at least each threshold. There is no carry: even twice the total number of monic irreducible quartics is less than p^4, whereas T≥p^8.

## Optimization and attainment

If the harmonic partition has weight h, its doubled multiset is forbidden to the R nonharmonic classes, which need distinct partitions. The cheapest R partitions excluding this one cost
[
 sum_{i=1}^{R} w_i + max(0,w_{R+1}-2h).
]
This includes h=0, when the harmonic class takes the empty baseline. The total extra cost h+max(0,w_{R+1}−2h) is minimized at floor or ceiling of w_{R+1}/2 and equals ceil(w_{R+1}/2). At these weights all selected partitions have weight at most w_{R+1}≤R, since partitions with the single part 1,…,R together with the empty one already give R+1 possibilities. Every class contains at least p(p²−1)/4 irreducible quartics, more than enough to allocate one distinct quartic per part. Using the block companion construction attains the budget exactly.

For p=7, the three ordinary classes can have codes empty, (1), (2), and the harmonic class can have physical partition (1), read as (1,1). Four blocks, or 32 named generators, suffice and are minimal. At eight generators the same four classes instead need three sequential equality queries. This is a finite group reconstruction result, not an arithmetic prime bound.
