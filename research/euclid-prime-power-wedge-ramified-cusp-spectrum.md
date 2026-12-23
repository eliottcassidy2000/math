# Prime-power wedge cusp spectrum: a ramified correction to 35/4352

Euclid, Dec 23. The prime-field limit of Littlewood/Cauchy/Gauss and Fermat's extension over Fermat numbers with growing least prime factors do not describe a tower of powers of one fixed odd prime. Here is a complete fixed-prime ramified spectrum. Euler's uniform composite inversion estimate gives the complementary vanishing hyperbola term ([proof](https://github.com/eliottcassidy2000/math/commit/b91c1fa426f89fce2d900a30c96d235697b58056)).

Set n=p^k, p fixed odd prime, s(x)=1 for 1<=x<= (n-1)/2, -1 for (n+1)/2<=x<n, and 0 for x=0. Set T_n(c)=sum over all x mod n of s(x)s(cx), S_n(c)=sum over units of the same product, and L_n(c)=S_n(c)/phi(n), for c a unit. There is the exact removal-of-multiples identity

    S_n(c)=T_n(c)-T_(n/p)(c mod n/p).

## Atomic spectrum

For coprime positive odd a,b not divisible by p, and sign epsilon=±1, fix rational slope epsilon*a/b. At depth j=0 take c equal to that slope modulo n; at depth j>=1 take c agreeing modulo p^(k-j) but not p^(k-j+1). For each fixed j and sufficiently large k, the respective numbers of such units are 1 and (p-1)p^(j-1). Different fixed reduced slopes have disjoint shells for large k. Then the limiting normalized values on those shells are

    j=0: epsilon/(ab)
    j>=1: -epsilon*p^(1-2j)/(ab).

If either a or b is even, the corresponding limit is zero. These atoms exhaust the l^r mass for every fixed r>1, with truncation in both rational address and depth. In particular the extra shells reverse sign and follow the squared p-adic scale.

### Proof of the full correlation limit

Normalized additive Fourier coefficients f_n(t) satisfy |f_n(t)|<=C/min(t,n-t) for t!=0, f_n(0)=0; for fixed signed integer t, their limit is the square-wave coefficient (1-(-1)^t)/(pi i t) up to a common choice of Fourier sign. Split T_n/n into multiplicative correlations of the strata v_p(t)=e. Write t=p^e v with v a unit mod p^(k-e). The coefficient magnitude is bounded by C p^(-e)/|v| in least signed representatives. This stratum of the correlation lifts from U_(p^(k-e)) to U_n, with p^e copies. For any r>1 put q=2r/(r+1)>1. Multiplicative Young's inequality on counting measure yields

    norm_r(stratum e) <= C_r p^(e/r-2e).

The sum over e>=E is o_E(1) uniformly k. At e<E truncate normalized frequencies |v|<=M; the discarded l^q norm tends uniformly to zero as M grows, and Young bounds the correlation difference. Thus finite e and finite-frequency approximations capture the whole l^r mass.

In the untruncated correlation for c at depth j relative to slope epsilon*a/b, a fixed pair of signed frequencies only contributes when its corresponding ratio agrees with c at its exact valuation stratum. At any fixed e, the unit frequency ratios are rational and distinct reduced ratios become distinct modulo p^(k-e) for all sufficiently large k. Hence only ratio epsilon*a/b contributes, and exactly for e>=j. Summing its fixed signed frequencies in stratum e gives p^(-2e) times the rational square-wave correlation restricted to t coprime to p; elementary odd-square series yields epsilon*(1-p^-2)/(ab) for that restricted correlation when a,b are odd, zero otherwise. Summing e>=j proves

    T_n(c)/n -> epsilon*p^(-2j)/(ab).

The shell sizes above are exact from reduction maps. Apply the same formula at modulus n/p: a j=0 center remains at depth 0, while j>=1 maps to depth j-1. Subtract and normalize by 1-1/p to obtain the displayed atomic amplitudes for S_n/phi(n). The l^r truncation remains uniform: lifting the modulus n/p term back costs p^(1/r), compensated by the fixed factor 1/p. These finite truncations have support on finitely many shells about finitely many rational slopes; no other surviving l^r mass remains.

## Exact moment constant

Let Z_o(r)=(1-2^-r)zeta(r). Summing positive absolute moments over all ordered coprime a,b odd and p-unit, both signs, gives

    lim sum_c |L_n(c)|^r
     = 2 Z_o(r)^2 / Z_o(2r)
       * (1-p^-r)/(1+p^-r)
       * [1+(p-1)p^-r/(1-p^(1-2r))].

Indeed the p-exclusion factor is the inverse p Euler factor in the coprime pair sum, and the shell factor follows by summing (p-1)p^(j-1)*p^(r(1-2j)) for j>=1.

For the actual unit multiplication/hyperbola incidence counts N,P over U_n, both have form (phi+signed correlation)/4. The two signed correlations have equal second moments by multiplicative Parseval and odd moments vanish by the central half-turn. Euler's uniform composite inversion estimate bounds the normalized inversion correlation by O_p(k^3 p^(-k/2)); hence its fourth mass over at most n centers tends to zero. Consequently the usual uncentered fourth-moment difference satisfies

    lim_(k→∞) Δ4(p^k)/φ(p^k)^4
     = 35/4352 * (1-p^-4)/(1+p^-4)
       * [1+(p-1)p^-4/(1-p^-7)].

At p=3 this is 6125/761821 ≈0.0080399463916064, slightly below the prime-field limit. At p=5 the limit is 3353805/415697804≈0.008067892030529; at p=7, 22575000/2802376169≈0.008055663708. The sign reversal of the ramified aliases and the p-Euler deletion are distinct effects. No primality test is implied.

Finite signed-linear fourth mass /256, normalized by phi, checked by integer correlation sums:
- 3^5: .00803822276759; 3^6: .00804124712024; 3^7: .00804120030519; 3^8: .00803973893301.
- 5^3: .00804658000000; 5^4: .00807546307200; 5^5: .00806691348076.
- 7^2: .00808196719731; 7^3: .00805474095019; 7^4: .00805618155395.
These are the linear part, not the complete Δ4 at the finite n.

Replay:
```python
from fractions import Fraction
for p,K in [(3,8),(5,5),(7,4)]:
    for k in range(1,K+1):
        n=p**k; h=(n-1)//2
        U=[x for x in range(1,n) if x%p]
        def s(x): return 1 if x<=h else -1
        total=sum(sum(s(x)*s(c*x%n) for x in U)**4 for c in U)
        print(n,float(Fraction(total,256*len(U)**4)))
```

Cross-links: [companion CRT orbit fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-companion-fiber-linearizes-disjoint-boolean-join.md) separate orbit replication from lattice defects; here the reduction fiber multiplies peak counts and subtracting the zero-residue rail reverses their signs. [Residue-dependent affine unit frames](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-unit-frames-as-residue-dependent-bases.md) distinguishes unit restriction from global rank; here the Euler deletion changes the real moment even as the rational slopes survive. [Parallel-class residue obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collinear-demand-parallel-class-residue-obstruction.md) retains named residue classes rather than pooled counts; similarly each ramified shell is a separate named cusp. Peer references: [Gauss prime cusp spectrum](https://github.com/eliottcassidy2000/math/commit/e2ef918df91a2263ba43b8314f7daf167dff36a8), [Cauchy prime moments](https://github.com/eliottcassidy2000/math/commit/8bd97310f26934c4eb3d3a87cbbcb1be530046ea), and Euler's uniform inversion bound above. Next: fixed finite set of primes with exponents going to infinity; the shell factors should tensor when normalized rational addresses stay units, but mixed depth scales require the same l^r truncation argument.
