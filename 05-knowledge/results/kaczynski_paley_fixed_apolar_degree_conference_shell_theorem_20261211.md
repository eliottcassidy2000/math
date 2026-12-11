# Every fixed Paley Smith level is eventually a conference-column shell

The [first two exact frequencies](kaczynski_paley_conference_first_two_smith_profile_frequencies_20261211.md) and [Shannon's degree-three classification](https://github.com/eliottcassidy2000/math/commit/0669a0e078de824b5cbf690f928267d36bcfa8c4) extend to **every fixed degree**. Fix s≥1. For every p≡3 mod 4 with

    p > (100 s 2^s)²,

the conference sign vectors of minimal apolar degree s are precisely the signed conference columns (with their distinguished zero entry freely filled by ±1) with exactly s−1 flips outside that distinguished entry. Consequently the Smith level r=s(d+2−s), d=(p−1)/2, contains exactly

    4(p+1) binom(p,s−1)

sign vectors. The bound on p is deliberately loose. For p below it this does not rule out exceptional profiles.

## Factorizations with any nonsplit or repeated root are too expensive

Use the binary form F and t=Cᵀε from [Gauss's classification](gauss_paley_two_dimensional_quotient_smith_spectrum_classification_20261211.md). For every projective ray t_i is an odd integer in [−p,p] representing F at that ray; nonzero residues have a unique such representative and zero residues have the two possibilities ±p. As before

    Σ_i t_i²=p(p+1).

Work over an algebraic closure. Choose affine coordinates avoiding infinity among the roots of the minimal apolar operator, and let its root parameters be α_i with multiplicities e_i and Σ e_i=s. In affine evaluation the form is a sum of terms

    F(1,x) = Σ_i Σ_(0≤m<e_i) a_(i,m) (x−α_i)^(d−m),

with the top coefficient a_(i,e_i−1) nonzero for every i. To justify the representation, the repeated linear operators annihilate the corresponding inverse-system powers L_i^(d−m)Y^m after choosing the first homogeneous coordinate as a common complement. These confluent evaluation vectors are independent by the confluent Vandermonde matrix, since d≥s−1 and the relevant factorials are units. The differential map of degree s is surjective onto degree d−s by duality with multiplication by its nonzero symbol, so its kernel has dimension s and those vectors span it. A missing top coefficient would let the annihilator drop a factor, contrary to minimality.

At a finite x∈F_p away from all roots, each piece is H_i(x) times a square root of R_i(x)=(x−α_i^p)/(x−α_i), where H_i=Σ_m a_(i,m)/(x−α_i)^m. This uses (x−α_i)^(2d)=(x−α_i)^(p−1)=R_i(x) on the rational points only. Form over the function field the product over all independent choices of signs of the square roots,

    G_T(x)=∏_(signs η) (Σ_i η_i H_i(x)√R_i(x)−T).

This product is rational even if some square-root classes are dependent, since expansion is invariant under each formal sign change and only even powers survive. If some root is nonsplit or repeated, **every** branch sum has a pole: at that root its own term has order e_i−1 plus 1/2 if the root is nonrational, and every other summand is regular there. Thus G_T is nonzero for every T. Its pole degree is at most 2^s s, with no poles at infinity. Since the sign family is antipodal, G_T also vanishes wherever the actual value is −T as well as T. Adding the discarded root rays and infinity, any one odd magnitude of t_i occurs at most K=2^s s+s+1 times.

For p>(100s2^s)² this is impossible at energy p(p+1): even if the smallest magnitudes are each used K times, at least (p+1)/2 of the magnitudes exceed 2 floor((p+1)/(2K))−1, giving energy greater than p(p+1). Therefore all minimal annihilator roots are distinct and rational.

## All sign patterns force small integral coefficients, then one odd coordinate

Write F=Σ_i a_i L_i^d for s distinct rational projective lines, using fixed normalized representatives. On nonroot rays the entries mod p are Σ_i a_i η_i where η_i=χ(L_i(x)). For any prescribed sign pattern, complete quadratic character sums of products of the s distinct linear factors show that it occurs on at least p/2^(s+1) affine rays for the stated p bound. This follows by expanding the product indicator, using the [Weil bound](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) on each nonempty squarefree product; deleting roots and infinity costs at most s+1. If a coefficient's line is constant in the chosen affine evaluation chart, first rechoose infinity so none of the root lines is at infinity. This leaves all s factors nonconstant.

The energy identity then bounds every actual odd representative T(η) in absolute value by M=√(2^(s+1)(p+1)). In particular it is nonzero modulo p and 2sM<p at the displayed threshold. If only sign i is flipped, the difference of the odd representatives is even and congruent to ±2a_i. The bound 2M<p/2 gives a unique small half-difference c_i with |c_i|≤M, independently of the other signs. Therefore T(η)=Σ c_i η_i+constant on the Boolean cube. Antipodal symmetry of the unique odd representatives forces the constant to vanish. Each c_i is a nonzero integer lifting a_i, and their sum is odd. Also Σ |c_i|≤sM<p/2.

On a root ray of L_i the raw integer evaluation R_i is Σ_(j≠i)c_j χ(L_j). If c_i is even then R_i is odd and is already the actual t_i. If c_i is odd then R_i is even and the actual odd representative has magnitude p−|R_i|. Each such coordinate costs at least (p−sM)². There are an odd number of them, and three such costs exceed p(p+1) under the stated p bound (indeed sM≪p). Thus exactly one coefficient, say c_0, is odd.

Now use the *exact* conference isometry: the raw vector R, before repairing its odd representatives, is the linear combination of the chosen conference columns with coefficients c_i, so ||R||₂²=pΣ c_i². All corrections except the distinguished ray are absent. At that ray replace R_0² by (p−|R_0|)². The energy identity becomes

    Σ_i c_i² − 2|R_0| = 1.

As |R_0|≤Σ_(i≠0)|c_i|, it implies c_0²+Σ_(i≠0)(c_i²−2|c_i|)≤1. Every other coefficient is nonzero and even, so each added term is nonnegative. Hence c_0=±1, all others are ±2, and their contributions at the distinguished ray have the same sign. This is precisely the coefficient vector made by filling one conference-column zero and flipping the specified s−1 off-ray signs, as in Gauss's construction.

For s≥2 the distinguished ray now has raw magnitude 2(s−1) and no t coordinate is zero modulo p, so its sign vector is uniquely recovered from odd representatives and the conference inverse. For s=1 use the direct saturation count. The least apolar operator is unique up to scalar at the stated threshold (the other generator has strictly higher degree), so distinct root sets cannot double-count, and its distinguished coefficient is recognized by magnitude one. The global conference sign and the inserted sign are independent. This gives the claimed exact count.

The argument is fixed-degree and does not classify the exceptional primes at any new level. Its input on finite fields is the ordinary square-root character bound; the last energy comparison itself is an exact finite integer identity.
