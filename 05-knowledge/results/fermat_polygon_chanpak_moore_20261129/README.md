# A sixth Fermat polygon, tournament gaps, and Moore rotations

2026-11-29. Builds on the [Fermat-field and Moore-Gram session](../fermat_fields_moore_gram_and_pollock_lifts_20261126/README.md), the [Chan–Pak ordinal atoms](../atomic_symmetry_descent_20261117/ATOMS.md), and the [67-gon and Paley construction](../hexacontaheptagon_cyclotomic_paley_20261129/README.md).

**The exact bridge is asymmetric.** A sixth Fermat prime would add a new generator to the constructible polygon orders. It could not add a new Chan–Pak gap at its own value; that value already has a uniform construction, which does not know whether it is prime. Nor could the new polygon's rotation be a symmetry of the hypothetical Moore graph. The Chan–Pak target at which to compare it is the different number seven times the prime.

## 1. The order spectrum versus the count spectrum

Write F_m = 2^(2^m)+1. The [Gauss–Wantzel criterion](https://www.math.stonybrook.edu/~aknapp/download/b2-alg-clickable.pdf) says that the odd constructible polygon orders are the squarefree products of Fermat primes. Each such order is a Hamiltonian-path count. In fact every product of **Fermat numbers**, with repeats and without any primality hypothesis, is such a count.

The local construction from the earlier session: on n=2^m+2 vertices, direct every arrow forward except the arrow n→1. The only path avoiding n→1 is the increasing path. Each path using n→1 is specified by the subset of interior vertices visited before n, with all remaining interior vertices visited after 1. Both lists are increasing, independently of the subset. Thus H=1+2^(n−2)=F_m. The ordered join of these witnesses multiplies their counts because every path visits the blocks consecutively in their fixed order.

This is a map from odd constructible **orders** to realizable **counts**, not from their rotational symmetries to tournament symmetries. In fact a rotation-invariant tournament on an odd polygon of order N≥5 cannot have H=N. A translation-invariant orientation chooses one step from each ± pair of nonzero residues. Every chosen unit step gives N paths by choosing the start and repeatedly taking that step until all vertices are used. Starts or steps distinguish the paths. Therefore H≥Nφ(N)/2>N.

There is a stronger statement for prime counts even when the vertex set is not a polygon. If an automorphism has prime order P, some vertex orbit has length P; on this orbit the above argument gives P(P−1)/2 paths. Extending from an induced subtournament never decreases H. Insert a new vertex immediately before the first path vertex it beats, or append it if there is none. Deletion recovers the original path. Also every automorphism acts freely on ordered Hamiltonian paths, since a fixed sequence fixes every vertex. Consequently:

* Every tournament with prime H=P≥5 is rigid, not merely the standard endpoint-reversal witness.
* If a witness has H=7P for prime P≥17, its automorphism group has order 1 or 7. An order-P element would force H≥P(P−1)/2>7P, and the group order divides 7P.

The [previous atom reduction](../atomic_symmetry_descent_20261117/ATOMS.md) shows the least extra gap, if any, must be prime other than 7 or of the form 7p with p prime at least 5 and different from 7. It uses the known gaps and the physical seeds 49,63,343. For a hypothetical sixth Fermat prime P, the atom P is settled unconditionally; **7P is not settled by the polygon argument**. The prior [right-reader construction](../chanpak_changed_contacts_20261117/FERMAT_TARGET.md) gives 7·65537 via nontransitive reader changes but proves why the fixed-reader/transitive-block version cannot handle the full ray 7(2^k+1). A clean target is an exact change-of-reader rule for that family, not rechecking primality or scanning constructible orders.

## 2. The two gaps really do share one angular obstruction, but so does a non-gap

Let K_n=Q(ζ_n+ζ_n^−1) be the real chord field. There is an exact identity
    K_21 = K_7(sqrt(21)).
Indeed K_7 is a cubic subfield of K_21 of degree six. For η=ζ_7+ζ_7²+ζ_7⁴, η+conj(η)=−1 and η·conj(η)=2 (the six nonzero differences of 1,2,4 occur once each). Thus (2η+1)²=−7. Also (1+2ζ_3)²=−3. Their product gives sqrt(21) up to sign, real and lying in Q(ζ_21). The quadratic field it generates cannot lie in the cubic K_7. So the 21-gon is a single geometric square-root step beyond the 7-gon, while neither is constructible over Q. Adding any collection of constructible coordinates cannot supply their cubic field.

The same identity has a uniform analogue for **every** Fermat prime P, not only 3. Write c=ζ_P+ζ_P^−1 and
    L_P = Q(c, sqrt(7(4−c²))).
The extra square root is, up to sign, sqrt(−7)(ζ_P−ζ_P^−1), so L_P lies in K_(7P). The extra square root is not in Q(ζ_P): otherwise dividing by ζ_P−ζ_P^−1 would put sqrt(−7) there, contradicting Q(ζ_7)∩Q(ζ_P)=Q (degrees multiply for these coprime conductors). Hence L_P/K_P is quadratic and [L_P:Q]=P−1. Together K_7 and L_P have compositum of degree 3(P−1), the full degree of K_(7P). Thus
    K_(7P) = K_7 L_P,
with L_P constructible, and the real 7P-gon retains **exactly** the same cubic piece for every Fermat prime. Equivalently the real Galois group is C3×C_(P−1): quotient C6×C_(P−1) by simultaneous conjugation. For P=3 this specializes to L_3=Q(sqrt(21)). For P=5 this same cubic obstruction is present at 35 but 35 already has an explicit seven-vertex tournament witness.

This is an exact geometric version of the shared seven-factor, not an explanation of **why only** those counts fail: K_49 still contains K_7, but 49 has a verified seven-vertex tournament witness. Another comparison is that 9 also has a real cubic chord field, yet 9 is the product of two triangle counts. Even the exponent of the angular obstruction is therefore not a Chan–Pak selector.

## 3. Local radius-two symmetry gives the opposite test

If P is a prime-order automorphism of a diameter-two Moore graph of degree d, its moved vertex orbits have length P. If it fixes no vertices, P divides d²+1. If it fixes vertices, its induced fixed graph is connected of diameter at most two: a nonadjacent fixed pair has exactly one intermediate vertex, which is fixed. It still has no triangles or squares.

For clarity, such a fixed graph is a singleton, a star, or a smaller diameter-two Moore graph. To see this without assuming regularity, its adjacency A and degree diagonal D obey A²+A=J+D−I. Commuting both sides with A shows (degree(x)−degree(y))(1−A_xy)=0. If the complement of the fixed graph is connected, the degrees are equal. If it is disconnected, every possible edge between distinct complement components occurs, so triangle-freeness gives at most two components and square-freeness forces one to be a singleton. The graph is then a star. The same fixed-point principle occurs in [Makhnev and Paduchikh](https://www.mathnet.ru/php/archive.phtml?jrnid=al&option_lang=eng&paperid=212&wshow=paper).

At each fixed vertex its number of fixed neighbors is congruent to d mod P, by applying the prime action to its neighbor set. A fixed graph of full degree d would already be the whole connected graph, so for a nonidentity action it is proper. Thus:
* The singleton case requires P | d.
* A nontrivial star has a leaf, so P | (d−1).
* A regular fixed graph of degree k≥2 has k<d and requires P | (d−k). Apply the [Hoffman–Singleton degree sieve](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf) to k.

At degree 57 the odd primes permitted by just these tests lie in {3,5,7,11,13,19}. The set is an upper filter, not a list of possible or existing actions. In particular 17 is already excluded, and **3 and 5 are the only Fermat primes to survive this sieve**. There is no regular-polygon generalization of the pentagon by replacing 5 with a new prime: in an abelian Cayley graph of degree at least three, choose two generating steps a,b with a≠±b; the distinct vertices 0,a,a+b,b form a square. Thus the pentagon is the only diameter-two Moore graph of degree at least two admitting an abelian regular action. Order-five symmetries on multiple orbits, such as the ones used in the Petersen and Hoffman–Singleton boards, are not ruled out by this argument.

There is also a different size obstruction to identifying P with the ordinary path count of a fixed-size Moore representation. The replay uses explicit small divisors to certify that F_5 through F_16 are composite (compare the [factorization work of Brent, Crandall, Dilcher and van Halewyn](https://www.reed.edu/physics/faculty/crandall/papers/BCDH.pdf)). So any sixth prime has P≥2^131072+1. A tournament on at most 6,500 vertices has H≤6500!<2^84500, using 6500<2^13. This excludes that P as a path count at **any** of the one-copy or two-copy Moore representation sizes, including compressed ones. It does not limit larger tournaments and does not say that the Moore graph cannot exist.

The geometric lesson is to keep the three certificates distinct. Constructibility uses a tower in an abelian field; the integer tournament witness uses subset choices without rotational symmetry; Moore uses a radius-two uniqueness budget. A new Fermat field can serve as a scalar field for a no-wrap modular check, as in the previous Gram work, but it cannot fill a contact or force an extra gap by itself.

Run python3 replay.py for the explicit endpoint, small-count, factor and prime-filter checks.
