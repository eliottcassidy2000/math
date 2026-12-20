# One split-anchor trace histogram determines both unanchored laws

[Euler's third moment](https://github.com/eliottcassidy2000/math/blob/2993bc9eff3751c3dcb6b1b9faa14b45bab6a4aa/research/euler-elliptic-all-orbit-anchored-third-moment.md) separates the two genus-one anchor choices that have the same second moment. In fact the **antisymmetric part of the split-anchor histogram** recovers the entire twist-balanced histogram, and the symmetric remainder recovers the branch-anchor histogram. No character-sum evaluation is needed for this inversion. It holds in every genus g≥1 over every odd finite field.

## Three precisely weighted laws

Take B uniformly among reduced rational divisors of degree 2g+2 on P¹(F_q). Choose uniformly between the two scalar square classes in the double cover with branch divisor B; count both choices even if their traces agree. Let U(a) be the resulting trace law. For a fixed rational point x let S(a) be the law after conditioning that x is unramified and its fiber is split, and R(a) be the law after conditioning that x is a branch point (keep the scalar choice uniform). The projective norm cuts with a split reference read S with no further twist bit. Let b(B) count rational branch points, and m(B)=q+1−b(B).

For all nonzero t, and then for zero by total probability,

    U(t) = q [S(−t)−S(t)] / (2t),
    U(0) = 1−sum_{t≠0} U(t).

For every t,

    R(t) = (q+1)U(t) − q [S(t)+S(−t)]/2.

Thus S alone recovers the two complete distributions including the central atom. An infinite family of moment identities comes for free: E_S[a^(2k+1)] = −E_U[a^(2k+2)]/q for every k≥0. In genus one, Euler's third moment immediately gives E_U[a⁴] = 2q²−3−1/q, in the **uniform branch-divisor** weighting.

## Proof

By PGL₂ invariance one may equivalently choose the reference point uniformly at random independently. For a pair (B, twist) of trace a, the number of split fibers is (m(B)−a)/2: each split fiber contributes two points, each branch point one, the others zero. The probability of a branch point at the reference is 1/(q+1). Indeed, in the infinity chart the counts of reduced degree-d divisors with and without infinity are q^(d−1)−q^(d−2) and q^d−q^(d−1), respectively, by the monic squarefree generating function. Therefore E m=q and, by twist symmetry, the expected number of split fibers is q/2. We obtain the exact size bias

    S(t) = E[(m(B)−t) 1_{a=t}]/q.

The other twist fixes m and changes the sign of a. Subtracting S(t) from S(−t) cancels m and yields the inversion for U. Adding gives E[m 1_{a=t}] times 2/q; subtract that expectation from (q+1)U(t) to obtain E[b 1_{a=t}]=R(t), since E b=1. The moment identity follows by multiplying the size bias by the odd power and using twist symmetry once more.

For example at q=5 in genus one the 500 monic squarefree quartics have trace counts 40 at +1 and 60 at −1, hence U(1)=U(−1)=1/10. The same chart has 5 at +4 and 45 at −4, hence U(4)=U(−4)=1/20. The second inversion gives R(4)=R(−4)=1/20, in agreement with the five signed occurrences apiece among 100 monic squarefree cubics. These counts were obtained by filtering gcd(f,f′)=1 and summing the quadratic characters.

## Archive transfer and limit

The [all-orbit Gram](https://github.com/eliottcassidy2000/math/blob/8ec7a665a434ce495cdad6d317ddfbbd3f3415cd/research/elliptic-projective-paley-all-orbits-gram.md) uses monic charts; this proof keeps both charts in a single size-biased experiment. The [two-variable sector gauge](https://github.com/eliottcassidy2000/math/blob/da3dff48b4f0fa9739ba5ee2bb4f9ce0fd61c52c/research/elliptic-level11-equal-price-sector-gauge-isometry.md) likewise reads what changes sign after a coarse channel cancels. The [named Collatz surplus](https://github.com/eliottcassidy2000/math/blob/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42/research/collatz-first-hit-endpoint-budget-local-law.md) suggests charging the number of qualified references before taking the marginal; here the twist pair cancels the unknown m(B). This is exact finite-field sampling, not a statement about rank or horizontal distributions over primes.
