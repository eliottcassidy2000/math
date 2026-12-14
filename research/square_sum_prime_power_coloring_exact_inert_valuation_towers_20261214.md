# Exact prime-power coloring of square-sum port graphs at odd centers

Fix a positive odd center C. The physical port graph has an edge between distinct sufficiently large positive roots x,y if x²+y²−z²=2C for an integer z. Fix an odd prime p. We ask for the least number of colors in a proper coloring that depends **only on the root modulo some finite power of p**. This is not the ordinary chromatic number of the integer graph, and using more than one prime can change the answer.

* If 2 is a nonresidue modulo p and v_p(C)=2q+1, the answer is
```
(q+1) χ(G_p) + 1,
```
where G_p has the nonzero square classes in F_p as vertices, joined when their sum is a square **including zero**.
* If 2 is a residue modulo p, or if v_p(C) is even, there is no proper p-power coloring with finitely many colors, for any finite p-power precision.

The finite chromatic numbers χ(G_p) at p=3,5,11,13,19,29 are respectively 1,2,3,3,3,5. For p=3 and C=27 the exact ternary residue-color count is three, yet the actual integer graph admits a **two-coloring** via mod 8 (see below). For p=11 or 13 and valuation one, the exact single-prime color requirement is four. This extends the [ternary cuts](https://github.com/eliottcassidy2000/math/blob/29b367d793ff8b9d6d9a7396b7f5a99e0bb55964/research/square_sum_physical_ternary_cuts_beyond_radial_half_20261214.md) and [inert-prime square-type graphs](https://github.com/eliottcassidy2000/math/blob/225198bd4e3fbfdff430333b38a5d31e734dd3be/research/square_sum_all_inert_prime_residue_cuts_and_small_palettes_20261214.md), which were cut guarantees rather than exact coloring results.

## 1. The one-prime local test always lifts at an odd center

Write D=2C, U=z−x, V=z+x. A p-adically feasible pair of endpoint classes mod p^N is realized by actual edges between arbitrarily large positive roots. This is the [free-sign reciprocity construction](https://github.com/eliottcassidy2000/math/blob/c93e74aa453486410304f3bed4396507bea69795/research/square_sum_center23_periodic_port_banks_local_global_20261214.md), with a different repair: at **2** the endpoints are completely unmarked, so choose U=1 or U=5 and y=1, V=(1−D)/U. Both choices give integral dyadic x,z because U,V are odd. Their Hilbert symbols with D have opposite signs: (1,D)_2=1 and (5,2C)_2=−1 for every odd C, by the dyadic unit formula. At all other unmarked odd bad primes choose U=1. At the marked prime retain the given local pair and a solution with U≠0, perturbing a zero factor within the endpoint classes if needed. Select the free dyadic value to make the product of the local symbols +1. Choosing U with these local factors and one auxiliary prime, reciprocity forces D to be square at the auxiliary prime; CRT then gives y, V, x, z exactly as in the cited proof. Equivalently the [reciprocity atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/6eee02b48f353dd3d0b3860cca45cffe51090444/abstract-concepts/free-sign-reciprocity-repair.md) says that the absence of a dyadic mark pays for the global repair. Only pairwise liftability is asserted.

## 2. Odd valuation at an inert prime gives an exact join

Suppose 2 is nonsquare mod p and v_p(C)=2q+1. Separate the levels i=v_p(x)=0,…,q and the terminal class v_p(x)≥q+1. Two roots in the terminal class cannot meet: the radicand then has odd valuation 2q+1. For two different levels, divide by p^(2i) for the smaller i. The radicand is the square of the first unit modulo p; it has a local square root. Thus the potential physical quotient joins all these levels completely.

Inside level i, attach the square label s=(x/p^i)² mod p. A conflict forces s+s′ square mod p, including zero. It cannot occur with s=s′ since 2 is a nonsquare. This gives an upper coloring by assigning separate palettes to levels, χ(G_p) colors to each nonterminal level and one to the terminal class. Modulus p^(q+1) suffices.

For the lower bound, refine any claimed coloring period to a power at least p^(q+1). At each level i choose one p-adic unit square lift σ_s for every nonzero square type s. If p≡3 mod 4 no two types sum to zero, and the lifts can be arbitrary. If p≡1 mod 4, partition the types into pairs {s,−s}, choose one lift in each pair, and choose its companion as D/p^(2i)−σ_s. This is a unit square in the required residue class by Hensel. Take roots of these lifts as the representative endpoints after scaling by p^i. Between distinct types with nonzero square sum the local conflict is automatic. A zero-sum paired edge also becomes a local conflict, now with square root zero exactly. Between levels all pairs remain locally conflict-eligible, and choose one representative in the terminal class. Applying the one-prime lift separately to each pair forces the colors on these residue representatives to properly color the complete join of q+1 copies of G_p and one vertex. The chromatic number of a complete join is the sum of the chromatic numbers. This proves the exact result without claiming a simultaneous physical copy of the join.

## 3. The other cases have a self-conflicting residue at every depth

It is enough to find one a∈Z_p with 2a²−D a p-adic square. The one-prime lemma then realizes a conflict between distinct large roots in the same class of a at any prescribed precision, which no coloring of those classes separates.

If 2 is square mod p and v_p(C)>0 take any unit a. If 2 is square and v_p(C)=0, the split equation z²−2a²=−D is solved over Z_p by choosing one linear factor 1 and the other −D. If 2 is nonsquare and v_p(C)=2q, scale by p^q and use surjectivity of the finite field norm from F_(p²) to F_p on the unit −D/p^(2q). A nonzero residue solution lifts by Hensel in one coordinate. This proves the claimed impossibility for all the remaining cases.

## 4. Independent cross-check and the center 27 contrast

Direct finite-color search gives the small G_p table. Zero is included in the edge test, not in the vertex set. For p=11 the graph is a pentagon; at 13 the square-zero edges are the matching of a triangular prism. The search recursively colors an uncolored vertex of largest saturation, trying all existing colors and at most one new color, with the canonical first introduction of colors; it returns the first feasible k. Exact certificate classes:
```
3:  [1]
5:  [1] [4]
11: [1,5] [3,4] [9]
13: [1,4] [3,12] [9,10]
19: [1,7,11] [4,6,9] [5,16,17]
29: [1,7,25] [4,6,13] [5,9,22] [20,23,24] [16,28]
```
At C=27, 2C=54. A conflict at any odd center has both roots odd. Modulo 16, 54≡6 and z is even; the equation forces z²≡4 and x²+y²≡10. Thus one endpoint square is 1 mod 16 and one is 9 mod 16. The mod-8 color given by which square type occurs is proper with two colors. This illustrates exactly the limit of the theorem: one prime can demand more colors than another, even though every claimed obstruction lifts to actual edges pair by pair.

## The complete dyadic answer for odd centers

For colorings depending only on a finite power of 2, the least number is **two** if C≡3 or 5 mod 8; it is **not finite** if C≡1 or 7 mod 8.

The two-color construction is the mod-8 square-type cut in the example, as also shown in [Ramanujan's dyadic construction](https://github.com/eliottcassidy2000/math/blob/dbee2813b54afff110fd049e5296dcec44ba49f8/research/square_sum_odd_coloring_three_coarse_dyadic_ternary_obstruction_20261214.md). Indeed z² is 0 or 4 modulo 16; for C≡3 or 5 one of these choices is excluded and the remaining x²+y² is 10 mod 16. The graph has an edge between positive distinct roots, e.g. use U=1 and a large odd y in V=y²−2C. Hence one color is not enough.

For the other two classes, we construct a dyadic self-conflicting point and show its marked pair lifts. At C≡7 mod 8 choose odd a with a²≡C+2 mod 16; this is possible since C+2 is 1 or 9. Then (a²−C)/2≡1 mod 8 is a 2-adic square and z=2 sqrt((a²−C)/2) gives a diagonal local point. Some odd prime 3 mod 4 divides C to odd order since C≡3 mod 4; at that unmarked prime, a choice of unit U of either quadratic type tunes the Hilbert sign. The CRT construction of section 1 now lifts x≡y≡a mod any 2^N to distinct large roots.

At C≡1 mod 8, set a=sqrt(C) in Z₂ and z=0. If C is not an integer square, choose an odd prime dividing C to odd order; since that prime is unmarked, either Hilbert sign with D=2C is possible by choosing a suitable unit U and y=1, making V integral. If C=s² with s odd, use a=s. At 2 the symbol of U=−s against D is the supplementary symbol (2/s). When it is +1 choose all odd local signs +1. When it is −1 some odd prime p|s has (2/p)=−1. At that unmarked prime choose U=p,y=0,V=−2s²/p, all integral locally; its Hilbert sign is −1 by the odd-prime formula. Thus the product can always be repaired and the diagonal dyadic mark lifts to distinct real integer endpoints. This rules out every finite dyadic residue coloring for C≡1 or 7, not just the two-color cut.

## A composite-modulus dichotomy: some finite periodic coloring exists exactly at nonnorm centers

For odd C, the entire integer port graph has a proper coloring by residues modulo **some** finite integer M if and only if C is not a norm from Z[√2]. Equivalently, at least one odd prime p with (2/p)=−1 must occur to odd order in C. This classifies the existence of a periodic coloring, not the optimal number of colors when several primes can be used together.

The easy direction follows from the single-prime construction above. For the converse, the stated characterization of positive odd norms is elementary. The ring Z[√2] is norm-Euclidean: round both coefficients in a division remainder, giving absolute norm at most 1/2. A split rational prime has an element of norm ±p by taking a greatest common divisor of p and r+√2 for a root r of 2 modulo p. The unit 1+√2 changes the norm sign. Inert prime valuations in norms are even, and any even power is the norm of the corresponding rational integer power. Thus the only obstruction is an odd inert valuation.

If C is a norm, choose a,w with a²−2w²=C. Multiplication by the norm-one unit 3+2√2, after making the positive real embedding positive, makes a,w positive and arbitrarily large. Then (a,a,2w) is a genuine **diagonal** solution of x²+y²−z²=2C, with U=2w−a>0 once a²>2C. Write V=2w+a. Keep U fixed and apply the integral parabolic move
```
y′=a+kU,     V′=V+2ka+k²U,
x′=(V′−U)/2, z′=(V′+U)/2.
```
It preserves y′²−UV′=2C. Taking k through large positive multiples of 2M makes x′ and y′ positive and distinct, and both remain congruent to a modulo M. This gives an actual same-residue edge for **every** composite period without any reciprocity or strong-approximation input. The diagonal solution is not itself a graph edge; the parabolic move is what turns it into arbitrarily large genuine edges.
