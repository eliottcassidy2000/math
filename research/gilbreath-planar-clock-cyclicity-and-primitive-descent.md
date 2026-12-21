# Isolated Singer prime cyclicity at all valuations; a Zsigmondy descent

Extend the [repeated-prime cyclicity test](https://github.com/eliottcassidy2000/math/blob/1d927913b55e0e976eb4be4afd02b2261cd2c1aa/research/gilbreath-planar-clock-repeated-prime-cyclicity-test.md) using the fixed-subgroup planar law.

## No valuation restriction for isolated Singer prime clocks
By Daza, Martos and Trujillo, [Non-existence of (p^m,k,1) difference sets](https://doi.org/10.1049/ell2.12394), no nontrivial abelian planar difference set has point-group order a proper prime power p^r, r≥2. Their proof uses the solution of x²+3=4p^r (only exceptional proper power 7³, which would have plane order18 and is excluded by ordinary multiplier constraints). Combine that published input with the fixed-subgroup law.

If d|m, 3∤m/d, and P=2^(2d)+2^d+1 is prime, then gcd(N_m,2^(3d)−1)=P. Thus the fixed subgroup of the 3d-th doubling power in any abelian group of order N_m is precisely its P-torsion G[P], because 2^(3d)−1 contains P to valuation one and no other primes dividing N_m. Its order is P^r where r is the P-primary rank. The difference-set fixed-point identity makes it a genuine nontrivial abelian planar difference set. The cited theorem forces r=1. Hence the entire P-primary group is cyclic **at every valuation**, not just v_P(m/d)=1. In fact any iterate whose integer gcd with N isolates one prime gives this same conclusion (if the gcd has higher p-valuation and |G[p^k]|>p, no such difference set can exist at all).

For example the 7-primary subgroup is cyclic for every m with 3∤m, regardless of the 7-adic depth of m. The analogous 73-primary conclusion holds whenever v3(m)=1. This conclusion uses no computational search.

## A descent when all Singer divisors are non-Wieferich

Let an abelian planar difference set of order q=2^m exist, and assume no prime divisor p of N_m is a base-two Wieferich prime (p²∤2^(p−1)−1). Suppose its point group is noncyclic. Then some p-primary rank≥2. Prime3 has valuation at most1, so p≠3. Write ord_p(2)=3d, d|m, 3∤m/d. Because p is non-Wieferich, v_p(2^(3d)−1)=1. If d=m, p divides N_m only once, contradicting rank≥2. Hence d<m, and H=Fix(2^(3d)) contains the noncyclic elementary group G[p].

This H is proper. For m≥3, the Bang–Zsigmondy theorem gives a primitive prime divisor of 2^(3m)−1, of order exactly3m; it lies in N_m and cannot be fixed at time3d. (The exceptional m=2 has N=21 squarefree; m=1 also squarefree.) See [Glasby et al., Primitive prime divisors and the n-th cyclotomic polynomial](https://research-repository.uwa.edu.au/files/21535004/Glasby_et_al_2017_PRIMITIVE_PRIME_DIVISORS_AND_THE_NTH_CYCLOTOMIC_POLYNOMIAL.pdf).

The fixed subgroup law makes D∩H a smaller planar difference set with noncyclic point group. Its order q' is even: a planar difference set invariant under doubling in an odd group, if its plane order is odd, has even cardinality and mod2 its indicator is idempotent under convolution. For every nontrivial character over an algebraic closure of F2, the original difference identity gives D̂^- D̂=1; idempotence makes both values 0 or1, so both equal1. The trivial character sees zero. Fourier inversion over the odd group therefore gives D=G∖{0} as binary sets, and the parameter equation forces |G|=3 and plane order1. Since H contains a noncyclic p-group, this trivial case is impossible.

If q' is not a prime power, we have produced a smaller counterexample to the abelian planar prime-power conjecture. If it is, then q'=2^m' with m'<m, and all primes of |H| divide N_m, so there are still no Wieferich divisors. Repeat. Strict descent terminates. Thus:

**Either the point group at order2^m is cyclic, or N_m has a base-two Wieferich divisor, or there is a smaller even non-prime-power abelian planar difference set.**

This is a conditional cyclicity reduction, not a solution of the general cyclicity or prime-power conjecture. In a range where the smaller prime-power conjecture has been verified (e.g. [Gordon's finite result through 2×10^10](https://arxiv.org/abs/2007.07292)), only the Wieferich-divisor condition remains to check. It connects the Zsigmondy innovation mechanism, the mod-p² missing-digit theme and the smaller self-certifying comparison in a single theorem.
