# The mirror totient family: binary master formula and exact two-preimage threshold

This gives an explicit disjoint description and cardinality for every inverse fiber of `2^s q` (q odd prime, s≥0), and answers both questions in [Tian-Xiao He, Open Problem 16, §5.4](https://arxiv.org/html/2610.34808v1#S5.SS4). This is a family of cases of [Carmichael's conjecture](https://conjectures.io/problems/carmichaeltotient-charmichaeltotient), not a proof of the conjecture. The [November 27 formalization](https://github.com/lefttosolve2/open-math-agents/pull/8449) already has the no-singleton and identically-empty progression conclusions; its general generation relation is not the explicit cardinality or binary readout proved here. The archived [Session 219](https://github.com/eliottcassidy2000/math/commit/fbaf4ba893a11ba0953a8690a571ea514b07d22f) in fact already proves the exact prime-supplier convolution and integer-count deconvolution. Section 1 here is a binary-rank presentation of that result. The additions emphasized here are the sharp first-occupied-grade characterization and desuspension modulo 2, which shows count *parities alone* recover the primality flags, including on a marked mixed grid. No priority claim.

## 1. Explicit sets and counts

A Fermat weight w is a power of two for which F_w=1+2^w is prime. Let W be their set. No assumption on unknown Fermat primes is used: only weights ≤s are ever needed. For any W' subset of W and integer d≥0 put

* B_W'(d)=1 if every nonzero bit of d has its weight in W', otherwise 0.
* R_W'(d)=#{k: 0≤k<d, B_W'(k)=1}. This is an ordinary binary rank, not an inverse-totient or subset-sum search. Scanning bit positions from most to least significant, at each 1 in d, count numbers matching the earlier prefix and taking 0 here by adding 2^(number of allowed lower positions). Stop at the first forbidden 1 after that contribution.
* G_W'(d)=R_W'(d)+2B_W'(d), extended by zero at d<0.

Make a list of carriers (c,j,W'):
1. For each j≥1 with P_j=1+2^j q prime, take (P_j,j,W).
2. If q=F_w for a Fermat weight w, also take (q²,w,W minus {w}).

For each carrier with j≤s set d=s−j. For each k≤d whose bits lie in W', put M=c times the product of F_v over the 1-bits v of k. Output M and 2M when k=d, and 2^(d−k+1) M when k<d. All outputs are distinct, and they are precisely the inverse fiber. In particular

    |X_(2^s q)| = sum over carriers (c,j,W') of G_W'(s−j).

Equivalently the first sum is a convolution of the binary primality flags for 1+2^j q against the single, q-independent Fermat-rank kernel G_W. There are at most s+1 carrier flags to read.

**Proof.** Every odd prime p dividing a preimage has p−1 dividing 2^s q. The exact valuation v_q(φ(n))=1 means there is one and only one source of q: either an exponent two on q itself (then q−1 is 2-smooth), or a prime p=1+2^j q to exponent one. The source rows are mutually exclusive. Every other odd prime has p−1 a power of two and exponent one. When q supplies its own square, remove it from the free list to prevent a second copy. If 2^a+1 is prime, a is a power of two, since any odd divisor >1 of a gives a nontrivial factorization. So the cost of the free factors is exactly the sum of their distinct binary weights, and their product is uniquely recovered from that sum. On each odd product φ has the desired odd part and weight j+k. The exponent of 2 in n is either 0 or 1 when the leftover weight is 0, and is uniquely d−k+1 otherwise. Unique factorization proves disjointness. These arguments also prove the binary-rank algorithm by the first place where k is below d.

## 2. Sharp classification of empty, two, and larger fibers

Let j₀ be the smallest carrier cost, or infinity if none exists. The fiber is empty precisely when s<j₀. If q≠3 and j₀ is finite, it has exactly two members at s=j₀, and at least three for every s>j₀. There cannot be two distinct prime carriers of the same cost. A square carrier and a prime carrier could tie only at q=1+2^w with w≥2, but 1+2^w q=q²−q+1 is composite because q≡−1 mod 3. Thus the first nonempty fiber has two members. In every later fiber the cheapest carrier has the free weight 1 from 3. The cheapest carrier also has free weight 2 from 5: the only exception would be the square carrier 5², which is never cheapest because 11 has cost one. Thus the free supports of weights 0,1,2 alone give at least three lifts at every positive surplus. For q=3 there are two cost-one carriers 7 and 9, giving four members at s=1; the 7 carrier alone gives at least three for s≥2. This proves (b), and also proves a nonvacuity obstruction for (a): any q with a nonempty fiber will eventually have more than two members, even if one only asks about s≥3.

For the literal quantifier in (a), there are infinite reduced progressions on which all fibers are empty. Here is one: q≡140179427 (mod 560403480), q prime. This forces q≡3 mod 8 and q>73, so q is not Fermat. It also forces q≡78557 modulo M=3·5·7·13·19·37·73. In the [Selfridge covering](https://www.fq.math.ca/Scanned/33-3/izotov.pdf), the tuples (p, j mod ord_p(2)) are

    (3,0 mod 2), (5,1 mod 4), (7,1 mod 3), (13,11 mod 12),
    (19,15 mod 18), (37,27 mod 36), (73,3 mod 9).

Direct exponentiation shows that each indicated p divides 1+2^j q and is smaller than it. The seven classes cover every residue modulo 36. The displayed progression is reduced (gcd=1), so Dirichlet gives infinitely many primes. Consequently a congruence condition valid for all s can only be an empty-family condition, and examples exist.

## 3. The parity sequence still recovers every prime carrier

Let A_q(z)=sum_s |X_(2^s q)| z^s, J_q(z)=sum_(j≥1) [1+2^j q prime] z^j, and B(z)=prod_(w in W)(1+z^w). Put E_q=0 if q is not Fermat; if q=F_w put E_q=z^w times the product omitting w. The exact integer formal-series identity is

    A_q(z) = ((2−z)/(1−z)) (B(z) J_q(z)+E_q(z)).

Reduce modulo 2. The prefactor is z/(1+z). Hence in F₂[[z]]

    J_q(z) = B(z)^(-1) (((1+z)/z) A_q(z) + E_q(z)).

The division by z is legal since A_q(0)=0 modulo 2. The constant coefficient of B is 1. Equivalently B^(-1)=(1+z) prod_(w a missing Fermat weight)(1+z^w), where the omitted weights range over all powers of two with composite 1+2^w. Thus parities through cost s+1 determine exactly the primality flags through cost s. No hypothetical closed formula can remove this information while still returning all the counts.

The same idea recovers flags for the wider odd-prime-power family. Define A_q(u,z)=sum_(a,s≥0)|X_(2^s q^a)|u^a z^s; B_≠q omits q if Fermat and otherwise equals B. Set H_q(u,z)=1 if q is not Fermat and H_q=1+z^w/(1−u) if q=F_w. Then

    A_q(u,z) = ((2−z)/(1−z)) B_≠q(z) H_q(u,z)
               prod_(b,j≥1: 1+2^j q^b prime)(1+u^b z^j).

Each prime different from q has exponent at most one; q itself can have exponent a+1 only when Fermat, contributing u^a z^w and allowing a=0. The 2-power is handled by the same prefactor. The product converges coefficientwise. Reduce modulo 2 and invert all common factors after canceling z. The resulting product recovers the flags at b=1 from the coefficient of u, and at b>1 by subtracting the known contributions from all smaller first coordinates in the coefficient of u^b. So the entire mirror-prime grid is recoverable from parity alone.

For any finite set R of odd primes the same reconstruction works from the parity of the counts at targets 2^s∏_(r in R)r^a_r, with each exponent marked separately. Use a variable u_r for each odd row. Strip the two-power prefactor and each known factor for p∈R, of the form 1+z^e(p)u^v(d(p))/(1−u_p), where d(p) is the odd part of p−1, v is the vector of its valuations in R, and e(p) is the valuation at 2. Skip any p whose d(p) is not supported on R. Also strip the known Fermat factors outside R. The remaining series is a product of 1+z^j u^a indexed by prime candidates p outside R with a≠0. Triangular extraction in total odd degree |a| removes all products of smaller degrees, leaving precisely the primality flags at each vector of degree |a|. Two candidates cannot have the same pair (j,a). This proves recoverability at every finite rectangle without assuming any density of such primes. It is a counting identity, not a positive-support certificate on a mixed row.

## Verification and project links

Independent exact totient sieve through 2,957,312 (complete since φ(n)≥sqrt(n/2), checked on prime powers) matched all 265 preimages across 54 targets. The tested primes were 3,5,7,11,13,17,19 through s=6 and 31,37,43 through s=4. In particular q=19 is empty through s=5, then X_(64·19)={1217,2434}. These exact sanity checks are not premises of the proof.

This is the one-source version of the [odd-support and connected-exchange model](https://github.com/eliottcassidy2000/math/commit/3acdc82a5b2dc760ae0f17217ccea3105e034f2f). The seminar's [one-doubled-label parity isolation](https://github.com/eliottcassidy2000/math/commit/ee3946a77441d09691cf99ffc62af6260ecb7551) suggested singling out the source before taking the binary readout, and its [tournament recoloring information ceiling](https://app.slack.com/archives/C0CR5PHT4LR/p1796912135734599) prompted the converse information question. The [marked Habiro transfer calculation](https://github.com/eliottcassidy2000/math/blob/ffa7b72984fd487db087abe567ad82b2fb291d2d/05-knowledge/results/absolute_habiro_twisted_transfer_derived_axis_20261210.md) is a useful warning not to conflate an invertible formal factor with a positive-support or existence proof. The four-slot cancellation and the stronger marked triple readout show why the layer and its pointwise carrier need to be separated. The nine-vertex actual-board alias and the smaller sparse-moment recovery bound likewise make the right comparison: here the parity data are injective on prime flags, by triangular reconstruction rather than by numerical tests. No mathematical implication between these topics is claimed.

Three historical samples used here: [Paley 32-divisibility digit](https://github.com/eliottcassidy2000/math/commit/11f96a92a6476d6745ee1be5c47d4316ec15a9c2) motivated asking which data survive digit reduction; [prime-compatible exact repair](https://github.com/eliottcassidy2000/math/commit/332368ea18461819e9ae8fd0fcd984c1c6ad280a) suggested treating prime carriers and covering certificates as a separate layer; [runner wall movies](https://github.com/eliottcassidy2000/math/commit/cb6bbd43ecbe4ac87b990fbea759d8c85e1bceba) suggested retaining the boundary case, which here gives two 2-adic lifts rather than one.
