# Exact cubic criterion for Schur packing of unit doubling orbits

**Theorem.** Let d>1 be odd, let H=⟨2⟩ in U_d=(Z/dZ)^×, and suppose |H| is odd. The orbits in Q_d=U_d/H admit a partition into triples of distinct classes with representatives A+B=C mod d **if and only if** 3 divides |Q_d|. In particular this applies when the doubling order itself is a multiple of three, and also when no prime factor of d admits its own unit-orbit partition.

This completes the unit-stratum question from the [short reflection-clock deficit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/matrix-tournament/short-reflection-clock-packing-exact-orbit-deficit.md), [mixed synchronized lift](https://github.com/eliottcassidy2000/math/blob/1ab02759b9397772385581746e1c7b3b43b4c429/research/satake_mixed_prime_schur_orbit_lift_and_delayed_doubling_20261214.md), [Euler's primitive-root packets](https://github.com/eliottcassidy2000/abstract-structures/commit/e1430a64abcae7b627bdad425bff0649ca3315fe), and [Ramanujan's composite cubic-character idea](https://app.slack.com/archives/C0CR5PHT4LR/p1797234104748969). It is not a classification of packings that mix different additive-order strata.

## 1. The nine local cells are nonempty

Let p≥19 be prime, p≡1 mod 3, and χ a nontrivial cubic character. For any cubic roots u,v of unity, the number N of x with x≠0,−1 and χ(x)=u, χ(1+x)=v satisfies

    9N ≥ p−8−2√p > 0.

Proof: expand the product of the two three-term character indicators on F_p minus 0,−1. The constant term is p−2; each of the four single-character sums has magnitude 1, by complete character cancellation and deletion of the other endpoint. The two double terms with inverse characters have magnitude 1; substitute t=x/(1+x) to sum a nontrivial character on F_p minus 0,1. The other two have magnitude √p. Indeed, substitution y=−x gives a unit times a Jacobi sum J(A,B)=Σ_y A(y)B(1−y) where A,B,AB are nontrivial. With e(t)=exp(2πit/p) and G(A)=Σ_x A(x)e(x), grouping G(A)G(B) by x+y gives J(A,B)G(AB); the zero-sum group vanishes. The identity |G(A)|²=p follows by grouping x/y for nonzero y: the inner additive sum is p−1 at ratio 1 and −1 otherwise. Subtracting the eight error bounds proves the claim.

## 2. The global kernel tiles the quotient

Necessity is counting. If 3 divides |Q_d|, take any nontrivial cubic character χ of that finite abelian quotient and view it on U_d. It decomposes over prime powers, with all local cubic characters factoring modulo their primes: the principal-unit kernels have prime-power size and 3 does not divide d (otherwise the doubling order would be even).

At least one nontrivial local factor occurs at p≥19. The only smaller primes congruent to 1 mod 3 are 7 and 13; 13 cannot divide d (doubling has even order), and a character supported on 7 alone is nontrivial on 2 because 2 has order three mod 7 and is not a cube there. Such a character would not descend to Q_d.

At all primes other than this p choose x≡1. Their contributions to χ(x),χ(1+x) are fixed nonzero cube roots of unity. At p choose its two local colors to compensate for them, by Section 1. CRT gives x with x and 1+x units and with χ(x)=ω, χ(1+x)=ω². For one representative k of each class in ker(χ:Q_d→μ_3), take (k,kx,k(1+x)). The three entries belong to different fibers of χ and each fiber is covered exactly once by its kernel translates. Every triple is literally additive in Z/dZ. This is a constructive sufficiency proof.

Examples: at p=919, ord_p(2)=153 and the doubling quotient has six classes. The cube-root packets that require order prime to three cannot be used, but the character construction works (one chart uses x=10). At d=7·73, neither factor has quotient size divisible by three (sizes two and eight), but ord_d(2)=9 and |Q_d|=48, so the unit stratum has 16 triples. The pure strata at 7 and 73 need a separate argument; a mixed-unit packing alone makes no claim about the full composite short-hop optimum.

## 3. Consequences and a positive-density genuinely new subclass

For a prime p of odd doubling order, the classification says precisely that a perfect partition exists when p≡1 mod 3 and 2 is a cube modulo p. If this holds for every odd-order prime factor of a terminal gcd g, then each odd additive-order stratum d|g has a cubic quotient: lift the local cubic character from any eligible prime factor to d. The [short-hop route theorem](https://github.com/eliottcassidy2000/math/commit/5813ae3adf3ccc94f16ac886cf287054caeb969f) therefore gives the exact three- or four-hop packing (m+1)/2−O(g)/6 with O(g)=Σ φ(d)/ord_d(2) over odd-order d>1 dividing g. More generally the same holds whenever each individual summand is divisible by three. This hypothesis is sufficient, not necessary when routes are allowed to join different strata.

There is a concrete density-1/108 subclass of the new case 3 | ord_p(2): take p≡55 mod 72 with 2 a cube but not a ninth power modulo p. Then p≡7 mod 8, so 2 is a square and, because v_2(p−1)=1, its order is odd. Also p≡1 mod 9, and not being a ninth power means that its order is divisible by three.

For the density calculation set F=Q(ζ_72), α=2^(1/9), L=F(α). The degree [L:F] is nine: L/F is Galois with group in μ_9, and a smaller group would fix α³, which would put the nonnormal real cubic field Q(cube root of 2) in the abelian field F. Thus [L:Q]=216. The automorphism ζ_72↦ζ_72^55 fixes ζ_9. Its nine lifts send α to ζ_9^jα; exactly j=3,6 fix α³ but not α. These two lifts form a conjugacy-invariant set: the cyclotomic restriction is fixed, and the fixed-root conditions on the split-modulo-p cube and ninth-power equations are conjugacy invariant. Equivalently, conjugation on this fiber multiplies j by a unit modulo nine. Outside ramification Frobenius fixes all or none of the cube roots, and likewise for the ninth roots, since p≡1 mod 9. [Chebotarev](https://math.mit.edu/classes/18.785/2021fa/LectureNotes28.pdf) gives 2/216=1/108. This is a subset density, not the density of all perfectly packable primes.

The companion replay checks the entire odd-order subclass through d=5000, constructs disjoint triples in all eligible quotients, and records the first examples with 3 dividing the doubling order. Status: proof for the unit-stratum theorem and stated reflection-clock corollary. No assertion about global Satake realization, absolute shtuki, or an open Erdős problem.
