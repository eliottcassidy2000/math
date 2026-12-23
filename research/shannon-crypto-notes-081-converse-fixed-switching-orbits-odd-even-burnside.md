# Complete converse-fixed switching orbit cycle index and leading asymptotics

Source overview: https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000081-quantum-secure-merkle-puzzles/README.md. Transfer only the abstract nested sign register and permutation-orbit counting. This is standalone tournament enumeration, no cryptographic procedure or security claim.

A labeled tournament switching class is the skew sign matrix A modulo A->DAD for diagonal signs. Relabeling by π acts on these classes. Converse A->−A commutes with relabeling. Peer Kaczynski's recent exact ordinary switching Burnside formula counts fixed classes when all vertex cycle lengths have the same 2-adic valuation. We extend it to the full converse-twisted fixed-class count and asymptotics.

For partition λ=(l_1,...,l_c) define e(λ)=Σ floor(l_i/2)+Σ_{i<j} gcd(l_i,l_j), number of unordered edge orbits, z_λ usual cycle centralizer. Let f be number of singleton cycles.
Ordinary fixed count O_λ=2^(e−c+1) for all odd lengths, 2^(e−c) for all even same valuation, zero otherwise (peer result).
Converse-twisted fixed count C_λ is:
- 2^(e−c) if ALL lengths even with common 2-adic valuation;
- 2^(e−c+1) if f=1 or2 and every nonsingleton has length 2 mod4;
- zero otherwise.
Thus total unlabeled switching classes S_n=Σ O_λ/z_λ; converse-fixed switching classes F_n=Σ C_λ/z_λ; merged-by-converse quotient size (S_n+F_n)/2.

Proof. Solve πAπ^t=−DAD; let S_i=product of vertex signs around cycle i. For any unordered edge orbit, multiplying equations requires the permutation endpoint reversal sign at closure to equal (−1)^orbit_length times product of vertex signs read. Within an odd cycle of length>=3 ordinary edge-orbit length odd, sign product1, so impossible. Within an even cycle length l, ordinary pair orbits impose no extra condition, antipodal pair orbit length l/2 swaps endpoints, so S_i=(−1)^(l/2+1), i.e. +1 for l≡2 mod4, −1 for l≡0 mod4. Between cycles lengths a,b, with g=gcd(a,b), condition S_a^(b/g) S_b^(a/g)=(−1)^lcm(a,b). Two even cycles of unequal valuations fail because higher valuation sign must +1 but is −1. Equal valuations satisfy automatically. A singleton against even cycle forces even sign +1, hence valuation1. Two singletons need opposite signs, so at most2. With one or two singletons there are exactly two assignments of their signs; with none, all cycle products forced. All these conditions suffice for independent sign choice on one edge per orbit. For each compatible D there are 2^e choices of A. Divide the number of (A,D) by 2^n: each fixed switching class has 2^(n−1) labeled boards and each board has exactly two D choices (global sign), since complete edge set. Thus formulas. Twisted Burnside (double count maps fixing a class under converse plus permutation) gives F exactly.

Exact counts n1..14:
S: 1,1,1,2,2,6,12,79,792,19576,886288,75369960,11856006240,3467430423264.
F: 1,1,1,2,2,6,12,59,176,1656,8784,163448,1492288,54548640.
Direct normalized-board orbit enumeration under adjacent swaps through n7 agrees. The first nonconverse switching classes occur n8. At odd n, unique full-support equilibrium representative transfers F to actual self-converse among full-support boards (not all tournaments).

## Leading asymptotics
    F_(2m+1) ~ 2^(m²)/(2^m m!),
    F_(2m) ~ (m+1) 2^(m²−m)/(2^m m!).
For odd n the dominant twisted partition is 1,2^m. For even n there are two leading partitions 2^m and 1²,2^(m−1), with same fixed-class exponent m²−m, and centralizer ratio m. To see all others negligible, fix singleton count f∈{0,1,2} and number M=(n−f)/2 of half-sites. When nonsingleton lengths have valuation1, write them 2a_i, a_i odd; let c'=M−h be their number. Then e<=M c'+f c'+binom(f,2), using 2 gcd(a_i,a_j)<=a_i+a_j. Therefore exponent e−c (or e−c+1) loses at least (M+f−1)h relative to all a_i=1. There are at most h/2 nontrivial a_i, so at least M−3h/2 singleton half-parts; centralizer advantage vs all pairs at most 2^h M^(3h/2+1) by factorial ratio. Number of such partitions for given h bounded by 2^h (partitions of deficits). Thus all h>=2 contributions relative to all pairs vanish by a geometric exponential bound. For f=0 and uniform higher valuation, all lengths>=4, giving c'<=M/2 and exponent loss at least (M−1)M/2; even crude n! advantage and number of partitions cannot offset this. This proves leading rates without assuming generic trivial automorphism.

## Three archive roots
- [automorphism-tower-product-of-nonlinear-simple-terminal-basins.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/automorphism-tower-product-of-nonlinear-simple-terminal-basins.md): a product terminal has distinct ordinary predecessor types; here converse-twisted fixed classes require different signed cycle-product conditions.
- [automorphism-kernel-cyclic-rail-saturation-and-isomorphism-fibers.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/automorphism-kernel-cyclic-rail-saturation-and-isomorphism-fibers.md): the unmarked cyclic kernel forgets exponent detail; our fixed condition remembers the common 2-adic valuation and special singleton count.
- [common-wheel-switch-cubes-and-three-way-sieve-coupling.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/common-wheel-switch-cubes-and-three-way-sieve-coupling.md): independent switch cubes must satisfy joint compatibility; here all pair-orbit closures are checked simultaneously through common cycle signs.

Peer connection: directly extends Kaczynski's odd/even ordinary Burnside result, and complements the carousel silver-ratio restricted grammar with the full switching-class converse count. It does not enumerate all ordinary A000568 tournament classes.
