# Exact dyadic stride Smith staircase, and a Fermat-prime characterization by full paired defects

Combine [Gauss's dyadic primitive clock plateau](https://github.com/eliottcassidy2000/math/commit/4bfb363dcb3d2fc12a631dc82a899f33b4d506a9), [Shannon's named-coordinate integral reconstruction](https://github.com/eliottcassidy2000/math/commit/8ede65def83466b44ebaf72974bd15d88d80a2c4), and the [doubling orbit unit quotient](https://github.com/eliottcassidy2000/math/commit/b8a812d68b1069d6fe22b719f84b3bc36c114f2d). At the dyadic place every pairwise eigenvalue collision carries EXACTLY one of two possible positive lift depths. The additional-depth pairs form a matching. Full occupation of that matching characterizes the Fermat primes (p>=5) among all odd primes. This is an equivalent finite algebraic property, not a proof excluding a sixth.

## 1. Exact ratio lifting (2 or 3, never a deeper extra plateau)

In the unramified ring containing the real roots α=2+ζ^a+ζ^(−a) and β=2+ζ^b+ζ^(−b), for distinct a,b up to sign, their residue values are distinct units. Put η=α/β and F=αβ−α−β. Frobenius σ(α)=(α−2)^2 and similarly β. Direct subtraction gives
 η²−ση = 4(β−α)F / [β² σ(β)].
The denominator and β−α are units. So this defect has valuation 2+v2(F). Write s=α+β, t=αβ. Under σ, elementary expansion gives the exact identity
 σ(F)=F(t−3s+10)+2(4−s).
Since residues α≠β, s is a unit modulo2. If v2(F)>=2 the right side would have valuation exactly1, although Frobenius preserves valuation, contradiction. Thus v2(F) is either0 or1. In particular F≠0. Iterating the congruence comparison η² versus ση gives exactly the same valuation 2+v2(F) for η^(2^f)−η, where f=min{j:2^j≡±1 modp}: at every step the square of two units whose difference has valuation>=2 raises that difference valuation by >=1, whereas the corresponding σ-conjugate of the original defect keeps its exact valuation. After f steps σ^f fixes η.

Hence if the residue order of η divides an odd integer r0, v2(η^r0−1)=2+v2(F), since its order and 2^f−1 are odd and odd multipliers preserve valuation. For r=2^t r0 the valuation adds t by iterated squaring. If the residue order does NOT divide r0 the valuation is0. This proves the exact pair table:

 v2(α^r−β^r)=
 0 if their r-th residues differ;
 2+t if same residue but 1/barα+1/barβ≠1;
 3+t if same residue and 1/barα+1/barβ=1.

Bars denote residue field. The last condition pairs reciprocal residues by the fixed-point-free translation y→y+1, so the extra-depth pairs form a matching (no triple can occur). This requires no assumption about ordinary order primes or the full residue period.

## 2. All dyadic stride observation Smith factors

Observe a named coordinate at h successive stride-r times in the primitive B-clock (or inverse M-clock; same pair valuation). Shannon's consecutive observation theorem gives a unimodular named coordinate observation matrix at r=1. Over the unramified splitting ring B is integrally diagonalizable (distinct unit-difference roots via the cyclic basis). Thus the named row's coefficients on eigenvectors are all units: r=1 Vandermonde has unit determinant and the observation determinant is a unit. At any stride the Smith exponents are therefore those of the Vandermonde on nodes α_a^r.

Partition indices by their r-th residue. For a cluster of size s, let τ be the number of translation pairs y_a+y_b=1 whose two indices are in that cluster. Put e=2+v2(r). The exact contribution from this cluster, sorted, is
 e·j for j=0,...,s−τ−1;
 e·j+1 for j=s−τ,...,s−1.
The full observation Smith multiset is the union over clusters. 

Proof by Newton elimination over a DVR: greedily order the nodes, at each step choosing a new node minimizing the valuation of the product of its differences to the chosen nodes. The monic Newton polynomials give a unitriangular change from monomials. Their evaluation matrix is triangular with each entry of Newton row j divisible by its pivot, by the greedy choice; subtract the pivot column multiples to diagonalize without disturbing lower rows (the pivot column has zeros below). The valuations are nondecreasing since each new product has one more integral difference. This proves the Smith rule. Distinct residue clusters contribute zero to each other's choice costs, so greedily merge their internal lists. Inside one cluster, initially pick all singleton classes and just one representative of each exceptional pair; a new node then has only ordinary valuation e to the previous internal nodes. After s−τ picks, all remaining nodes are the opposite endpoints of those pairs and have exactly one extra valuation. Their list is as displayed. The unramified scalar extension preserves all base dyadic valuation exponents.

Direct independent 2-adic elimination (90-bit working precision) checked 175 stride matrices at p=5,7,11,13,17 (strides1..32 plus d2,2d2,4d2). At full residue period r=d2, sample Smith profiles:
 p5,d2=3: (0,3);
 p7,d2=7: (0,2,4);
 p11,d2=31: (0,2,4,6,8);
 p13,d2=63: (0,2,4,6,8,10);
 p17,d2=15: (0,2,4,6,9,11,13,15).
The p5 and p17 profiles have the entire matching occupied, while the others have no extra pairs. There is no numerical precision assumption in the theorem.

## 3. Full dyadic matching characterizes Fermat primes

Let y=1/barα and P_h(Y)=det(I−Y B) mod2, a degree-h monic polynomial with the distinct y values as its roots (det B=1). The extra-depth matching count globally is half deg gcd(P_h(Y),P_h(Y+1)). At full residue-modulus clock period all indices lie in one residue cluster. Every index belongs to an extra-depth pair iff P_h(Y+1)=P_h(Y).

**Theorem:** for p=2h+1 prime >=5, this full-pair property holds iff p is a Fermat prime.

A direct polynomial proof, avoiding any conjecture about multiplicative orders: over F2 define F_0=F_1=1, F_j=F_(j−1)+Y²F_(j−2) for j>=2, and F_(−1)=0. The path determinant gives P_h=F_h+Y F_(h−1), including P_0=1. The continuant identities
 F_(2k)=F_k²+Y²F_(k−1)²=P_k²,
 F_(2k−1)=F_(k−1)², F_(2k+1)=F_k²
follow by induction in the two consecutive recurrence terms. All F_j contain only even powers of Y.

Let ΔR=R(Y+1)+R(Y). An odd-degree polynomial cannot be invariant under translation by1 (its difference has nonzero leading term one degree lower), so h must be even, h=2k. Then
 P_(2k)=F_k²+(Y²+Y)F_(k−1)².
Its translation difference vanishes iff ΔF_k=ΔF_(k−1)=0, since Y²+Y is not a square in F2(Y) (simple zeros). Call this simultaneous invariance condition I(k).

Exact recursion: I(1) is true. If k=2r+1>1, simultaneous invariance of F_r² and P_r² is required. Their difference is (Y F_(r−1))². A nonzero polynomial Y times a polynomial of even powers cannot be translation invariant: its translation difference is Y ΔF_(r−1)+F_(r−1)(Y+1), a sum of odd and even powers, with the even summand nonzero. Thus odd k>1 is impossible.
If k even, k=2r, I(k) requires ΔP_r=0 and ΔF_(r−1)=0, equivalently ΔF_r=F_(r−1) and ΔF_(r−1)=0. If r=2s+1 is odd, the first equation after taking square roots gives ΔF_s=P_s, impossible because the left contains only even powers while P_s has a nonzero odd part for s>=1, and s=0 gives 0=1. If r=2s is even the two equations reduce to ΔP_s=F_(s−1), ΔF_(s−1)=0, equivalently ΔF_s=ΔF_(s−1)=0, i.e. I(s). Therefore I(k) holds exactly when k is a power of4. 

Consequently full translation invariance occurs iff h=2·4^j, j>=0. Then p=2^(2j+2)+1. Primality forces the exponent to be a power of2 (an odd divisor >1 would give the usual x^a+1 factorization). Conversely every Fermat prime p>=5 has h of this form. This is an exact equivalent condition expressed by maximal occupation of the extra Smith direction, including every hypothetical future Fermat prime. It does not prove that only the five known Fermat primes exist.

Another check: at Fermat prime p with Q=p−1=2^(2^n), ζ lies in the norm-one group of F_(Q²), of size p. The reciprocals y=1/barα run through the trace-one half of F_Q (the quadratic T²+αT+1 is irreducible when Tr(1/α²)=1), and since Tr(1)=0 for n>=1 that half is translation invariant. This directly explains the full-pair case as a dyadic affine geometry. The continuant proof gives the converse even without using irreducibility/factorization of the mod2 cyclotomic polynomial.

## Archive crosswalk

- [Golden Pisano clock and dyadic plateau](https://github.com/eliottcassidy2000/math/commit/c0f0276cb1e6574ad09f46ab97a07cdf5dacadcd): p5 has the extra ratio depth3, yet each single eigenvalue has depth2. The pairwise matrix read uncovers exactly that extra unit of information.
- [Hidden mixed direction](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction): two residue charts can agree while the collision between their unit slopes distinguishes a matched pair. The exact Smith profile prices that difference, not just determinant mass.
- [Fermat/Bott clock](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fermat-bott-clock) and [recursive curvature/duality](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/curvature-and-duality): the power-of-four step is now a literal iff recursion I(4s)=I(s), with the two odd alternatives excluded. This is an exact characterization of a prime being Fermat, not a nonexistent-sixth claim.
- [Named lattice](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice): every new dyadic stride factor t is retained in all cluster exponents, while the translation matchings add one to the final τ entries.

The theorem supplies a concrete Fermat-prime equivalence and all dyadic stride Smith data; it makes no claim that the full-pair property ceases after p65537. No unrestricted arithmetic conjecture is resolved.
