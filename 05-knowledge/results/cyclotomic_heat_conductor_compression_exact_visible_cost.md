# Conductor compression gives an exact finite minimum for heat phase cost

This continues [Shannon's realization of every real odd cyclotomic subfield](https://github.com/eliottcassidy2000/math/commit/6dc1f7fc26a1008fce0da55ce063b34a2ab74f1d), [Shannon's fixed-only sign partition minimum](https://github.com/eliottcassidy2000/math/commit/c3bc51da92a149607265c676cc9245451ec6955c), and [Euler's complementary odd multipliers](https://github.com/eliottcassidy2000/abstract-structures/commit/a59203a525fc7d4f385a97aa778f4a8ab53afd73). We take the heat model's exact signed-phase stabilizer rule as established. These are theorems about visible fixed mass of actual odd regular replacement blocks, not the cost of growing blocks or a comparison theorem for arithmetic shtukas.

Let K have minimal odd conductor D≥3. Write H=Gal(Q(ζ_D)/K) inside U_D=(Z/D)^×, so −1∈H. Every physical heat mark realizing K compresses to another physical mark of **no greater visible fixed mass** with the following normal form:

1. Every visible reduced conductor k divides D.
2. At each used k the support is one coset of H_k/{±1}, where H_k is the image of H in U_k; weights are equal on that coset.
3. The common growing filter G can be taken to be the lcm of the finitely many divisibility multipliers g, where the fixed block sizes are d=kg and gcd(k,G/g)=1.

Consequently an exhaustive search for the optimum is finite, even though no bound was imposed on input conductors or on the growing filter. Moreover, if K has any fixed-only realization, **allowing arbitrary growing filters cannot improve its least visible mass**. For instance the full real conductor-45 field costs 24 even in the unrestricted model.

## Proof of physical compression

Use the heat rule: with common odd filter G, a fixed size d has g=gcd(d,G), reduced conductor k=d/g, and signed phase aG/g in U_k/{±1} (a is a common unit from the dyadic clock). Its mass contribution is d. Discard invisible k=1. If L is the lcm of the original reduced conductors, then D divides L: in the common field of conductor lcm(D,L), the two reduction kernels generate the kernel of reduction modulo gcd(D,L), by CRT prime-power coordinates, so the intersection of the two cyclotomic fields has precisely that conductor at most. Minimality of D gives the assertion.

For each originally used k put j=gcd(D,k). The image in U_k of the full stabilizer in U_L is the inverse image of H_j under reduction U_k→U_j. Indeed a lift with prescribed residues mod D and k exists exactly when they agree mod j, and it can be chosen a unit mod L. Thus each originally occupied phase orbit under this image has constant positive mass; its projection in signed U_j is exactly one H_j-coset. Choose one such occupied orbit and, for every phase of its projection, keep the blocks contributing to just one representative of that phase. If multiple original k give the same j keep only one of them, and discard j=1. Replace every retained block d=kg by d'=jg. Because gcd(k,G/g)=1 we have gcd(j,G/g)=1, so the reduced conductor really is j and the phase is exactly the old phase projected to j. All selected representative weights from that orbit were equal; they are rescaled by the common factor j/k. Mass cannot increase.

The new overall stabilizer on U_D is the intersection of the pullbacks of H_j over the retained j. It contains H. It is contained in H because a multiplier in that intersection, lifted to U_L, belonged to the H-image at **every old k** and therefore stabilized every old weight vector. Thus the field is unchanged. This argument deliberately avoids summing projected vectors of unrelated original marks; such a sum could create spurious symmetry.

Finally replace G by the lcm G' of the selected g. The ratio G/G' is coprime to each used conductor j: at a prime dividing j, the associated g already had the full prime valuation of G. Hence all local phases move by a common unit translation and their stabilizers are unchanged. When G'>1 one growing family of size G' suffices. No retained visible fixed size equals G' because it has reduced conductor j>1. Units a=1 modulo all needed block sizes can be obtained on an infinite dyadic subsequence. Odd sizes are realized by odd cyclic tournaments as in the starting construction.

## Fixed-only optimality survives growth

If a field was realized by fixed-only blocks, each size k imposes exactly the condition that its unit be ±1 modulo k. At D the resulting H is a sign partition on the prime-power coordinates: each component uses a common sign, since an odd prime detects the sign on every overlap. Modulus 1 can be ignored.

Consider any normal-form realization with growth. At each used divisor k, split k into factors k_c according to that same sign partition, omitting 1. The group H_k is exactly the product of the separate diagonal signs on these factors. So fixed-only blocks of sizes k_c impose precisely the same constraint and cost at most k (product at least sum for two or more nontrivial odd factors). The previous physical mass at k is at least k. Doing this for every k and dropping duplicate fixed sizes proves unrestricted optimality of the best fixed-only configuration. In particular the 9 and 15 construction of mass 24 stays optimal against arbitrary filters.

As a warning against forcing a single conductor, the compositum of the full real fields of conductors 5 and 7 has conductor 35 but costs exactly 12: fixed sizes 5 and 7 attain it, and incorporating both primes in the reduced lcm costs at least 5+7 unless one block already costs at least 35.

## A bounded exact optimizer, and a short formula when D is essential

For each divisor k of D choose to use or not use it; for each used k choose one signed H_k-coset. Require the intersection of the corresponding subgroup pullbacks to be H. Enumerate multisets of positive odd g on these marked phases, subject to equal total g-weight at each phase of its coset; set G=lcm of all g and test gcd(k,G/g)=1 and the predicted phase. Score the total sum of kg. A stopping budget is B=2D²·|H|/2: on conductor D alone, each signed class representative t (the odd lift between 1 and D−1) can use t and 2D−t. They share a signed phase and sum to 2D. Take G coprime to D as their common lcm; inverting or translating a subgroup coset does not change its stabilizer. Thus only g≤B and at most B terms ever need be checked. This makes the minimization exact for **all** D without imposing coprimality between the common filter and D in an optimal multi-conductor solution.

If H is strictly smaller than the intersection of all pullbacks of its images on proper divisors, then some used conductor **must** equal D in the normal form. Keep just that orbit and remove all other blocks. This is automatic at a prime-power minimal conductor: the proper divisors are nested, and failure of strictness would lower the conductor. The exact optimum in this case is
```
D · (|H|/2) · min over signed cosets C of H of
  min { w>0 : w ∈ intersection over t∈C of <t,2D−t> }.
```
Here t denotes the unique odd representative between 1 and D−1. Indeed any D-primary factor of the filter G divides every g at conductor D to full depth. Strip it at no cost to relative phases. After stripping, the generators in the signed residue t are precisely t or 2D−t plus nonnegative multiples of 2D, so their attainable totals form exactly the indicated two-generator semigroup. Conversely all the chosen g across the marked classes can use their lcm as filter and globally rotate/invert the classes. One needs to search only 1≤w≤2D.

Examples: besides the previously proved cubic cases 130 at D=13 and 2166 at D=19, this gives 2325 for the degree-five field at 31 (normalized w=25) and 4428 for the degree-five field at 41 (w=27). These numbers follow by looping over cosets and, for each t and integer w≤2D, testing if w−b(2D−t) is nonnegative and divisible by t for some integer b≥0 up to floor(w/(2D−t)).

## Closed finite candidate list: one reflected odd size can beat both recipes

No interval search over weights is actually needed for an essential conductor. For a coset T of signed classes in odd representatives, the only candidates that can minimize the weight are
```
2D,
lcm(T),
2D−t_* for t_*∈T with t | (2D−t_*) for every t∈T other than t_*.
```
Indeed for w<2D a representation in ⟨t,2D−t⟩ either uses only t, or uses exactly one copy of 2D−t and no other summands: that generator exceeds D, and adding a single t reaches 2D. At most one member t of a coset can use that exceptional generator for a fixed w, since w fixes t_*=2D−w. All others must divide w. Each displayed candidate is itself admissible for its coset, except that lcm(T) larger than 2D can simply be ignored.

This reflected exception is real. For the degree-seven field of conductor 43 the seven cosets in increasing-list form are
```
{1,7,37}, {29,31,41}, {3,21,25}, {15,19,39},
{5,13,35}, {9,11,23}, {17,27,33}.
```
Their lcms are 259, 36859, 525, 3705, 455, 2277, 5049, all above 86. The only reflected candidate below 86 is 49=86−37 from the first coset: the other two representatives 1 and 7 divide it. So the mass is exactly 43·3·49=6321. A witness uses normalized multipliers 1 repeated 49 times, 7 repeated seven times, and 49 once, with common filter 49. This is cheaper than every lcm-orbit construction and the uniform complementary-pair bound.

## Two signed phases: a Gaussian rectangle problem, with no reflected gain

Suppose D is essential and the signed stabilizer has order two, generated by the signed class of an odd t<D. Then the reflected construction can never improve the lcm optimum. If one mark is reflected, the other t' divides the resulting weight w, so w=t'ℓ. The ratio of the two classes is t. As the reflected mark is congruent to −w, the odd integer ℓ belongs to the signed class of t, hence ℓ≥t. It follows that w≥t; the coset {1,t} already attains w=t without reflection.

The exact minimum is therefore the least product AB over coprime positive odd A,B<D, each a unit mod D, with signed ratio B/A=t. Dividing a pair of coset representatives by their gcd preserves its ratio and sends its lcm to an equal or smaller product. Conversely a coprime pair realizes precisely that product. An O(√t) list suffices once t is known: scan units A≤√t odd, compute B as the odd representative of the signed class tA, and take the smallest product. The optimum has an ordered pair with A≤B and it is at most t, explaining the cutoff.

For prime p with two signed phases one necessarily has t²≡−1 mod p, so the exact rectangle problem is A²+B²≡0 mod p. Both odd coordinates imply A²+B²≡2 mod 8, hence A²+B²≥2p, and A²+B²≤(AB)²+1 gives the lower bound w≥√(2p−1). This bound is attained if 2p−1 is a square. However minimizing the product is not the same as finding the first Gaussian shell. At p=241, t=177 and the normalized products for A=1,3,5,7,9,11 are 177,147,395,1449,1323,209. Therefore the exact visible mass is 2·241·147=70854. The minimizing box (3,49) is on norm shell 10p, while the primitive norm-2p box (11,19), from 241=15²+4², has larger product 209. Thus the Gaussian shell and rectangle observers retain different geometric information even though both see the same signed involution.

## The growing filter itself: simultaneous optima below the cap

Let D be essential and w_min the exact normalized single-conductor cost. Even though the objective does not charge the growing filter, **every** physical realization needs G≥w_min. After the compression, select the one D-orbit; from each phase select just one associated multiplier g dividing G. Replace that block by G/g copies. Then the common weight on the D-orbit is G in D-normalized units, with the same feasible filter and phases. By minimality w_min≤G. Equivalently the argument can first strip the D-primary part of G and get the stronger bound w_min≤G/P.

If w_min<2D, the candidate-list proof makes each selected size multiplier divide w_min: use only the small t on a usual phase and the multiplier w_min itself, once, on a reflected phase. Thus their actual lcm is at most w_min. The preceding universal lower bound shows it is exactly w_min. In particular, both the globally least visible mass and the globally smallest admissible growing filter occur in the same physical witness. On the saturated branch w_min=2D the odd filter must instead be at least 2D+1. The claim on simultaneous minimization is restricted to the strict below-cap branch.

For two signed phases the strict branch always holds, so the least filter is precisely the minimum Gaussian rectangle product AB. For instance at p=241 the two optima are filter 147 and visible mass 70854. Thus the [subquadratic density theorem](two_phase_gaussian_rectangles_subquadratic_in_density.md) also says that the optimal common filter is o(p) in relative prime density.

## Filter-only price and filter price on the saturated prime mass face

For any essential D the minimum filter alone is the least odd G coprime to D whose divisor classes contain a whole signed H-coset. Indeed compression keeps a D-orbit, stripping the D-primary part can only shrink G, and each phase requires some divisor of the coprime remainder. Conversely one such divisor per class, repeated until weight G, gives a physical realization with that filter. This filter-only criterion does not assume a mass-minimizing representation.

At a prime conductor p, if the exact normalized mass is saturated at 2p, there is also a closed description of the least filter **among mass optimizers**. It is the minimum, over signed H-cosets, of the lcm of the odd pairs {t,2p−t} for all nonidentity representatives t in that coset; if the identity is present its multiplier can be 1 alone. To see necessity, first compress to p and one orbit. Any original mark of exact minimum mass cannot have paid for a second used orbit, for any other used conductor, or for a larger conductor that shrinks strictly under compression. A p-primary factor of G would multiply the local minimal weight by that factor and is also excluded. At an odd representative t≠1 both t and 2p−t are units distinct from 1 and cannot divide 2p. Exactly one of each is the only way to sum to 2p with allowed odd marks: a mark exceeding 2p is unusable; the larger generator exceeds p; and using more than one small generator with the larger one would exceed 2p. Conversely the lcm construction attains this certificate. Thus once the visible price saturates, distinct cosets can still matter materially to how large a growing filter the same exact mass requires.
