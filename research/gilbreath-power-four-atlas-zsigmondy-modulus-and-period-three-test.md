# The power-four atlas has an exact cyclotomic modulus

The [complete local grid test](https://github.com/eliottcassidy2000/math/blob/647402c1d4f58f7d6400265b03fb7e210ce491fe/research/gilbreath-power-four-complete-prime-grid-test-below-half.md) uses the denominators of the rational centers in the [short-arc orbit dictionary](https://github.com/eliottcassidy2000/math/blob/66402954de7e8f236955d5fc813dbc93093148e4/research/gilbreath-power-four-rational-orbit-dictionary-short-arcs.md). The exact modulus required by all **named** period tests through period R is

    L_R = lcm_(1≤j≤R) (4^j−1) = product_(1≤j≤R) Φ_j(4).
    log L_R = (3 log 4/π²) R² + O(R log R).

Every new period d≥2 contributes a primitive prime coordinate missing from all earlier periods. This asserts genuinely new arithmetic data for the labelled phases, not that every such residue changes the union of pass/fail conditions at every height.

## One explicitly marked orbit recovers almost the whole period divisor

Every center phase u of period d satisfies (4^d u=u\pmod1), so its denominator divides D=4^d−1. For d≥2 use the orbit whose carry word has one positive sign followed by d−1 negatives, and start at its positive position. With Q=4^(d−1), direct summation of the signed base-four series gives the phase modulo one

    u = (7Q−1)/(3D) = N/D,    N=(7Q−1)/3.

It is integral in this presentation because Q≡1 mod 3. The identity (12N−7D=3) gives gcd(N,D)∈{1,3}. The latter case occurs exactly when d≡2 mod 3, by cycling 4^(d−1) modulo 9. Then v_3(D)=1 (indeed D≡6 mod 9), and the sole missing factor is restored by the denominator 3 of the period-one fixed phases. Thus the lcm of all the denominators through R is exactly L_R. At an odd denominator b, the map (p\mapsto a p\bmod b) for the center a/b in lowest terms distinguishes all unit residue classes, so L_R is not just an upper period for the full labelled collection. If a candidate modulus misses a power of an odd prime occurring in b, two unit classes with different b-residues can be chosen equal modulo that candidate modulus by CRT.

[Zsigmondy's primitive divisor theorem](https://zenodo.org/records/2131326) gives a prime of multiplicative order d for base 4 for every d≥2; the exceptional base/exponent pairs do not apply. It is not 3, so it survives in the denominator of the displayed center and is absent from every earlier period. This is the exact link from primitive prime divisors to the new phase coordinate: changing that prime class does not change any earlier named grid reading.

For the product formula, fix an odd prime ℓ and (f=\operatorname{ord}_{\ell}(4)). The valuations of (Phi_j(4)) are zero except at (j=f\ell^a); the first is (v_\ell(4^f-1)) and each later one is 1, by the lifting-the-exponent identity and cyclotomic inversion. Their sum for j≤R equals the greatest valuation among the (4^j-1), proving the identity. Finally (log \Phi_j(4)=\varphi(j)\log 4+O(1)) uniformly by the absolutely summable correction (sum_{h\ge1}|\log(1-4^{-h})|); use the summatory totient estimate for the displayed asymptotic.

## A concrete third-period phase that neither earlier orbit sees

Work at arc widths between 5/21 and 21/85, where only periods at most three occur. The three center phases of the ++− rotation are 41/63, 38/63, 26/63, in that order; the reflected orbit gives the opposite branch. At δ=5/21+h, the positive-side budgets, as a function of the terminal phase in the displayed order, are h,4h,16h; the negative-side budgets are 4h,16h,h. This follows directly from the last-period formula: the offsets between the three signed positions 19/126,13/126,−11/126 are larger than the possible extra shifts on competing walls in this arc range.

Take (Q/n\to1/4), (k\equiv1\pmod6), and primes (p\equiv136\pmod{315}), so (p\equiv10\pmod{63}) and (p\equiv1\pmod5). The 38/63 center has lower-grid remainder 2 and terminal negative budget 16h. Its limiting cutoff is therefore
[
t>21/43+1/1032=505/1032.
]
The period-one cutoff in this prime class is (1/3+(8/9)(1/4)=5/9). The period-two cutoff is (5/11+3/(44)=23/44), because its wider lower budget sees the residue (3p\bmod5=3). Hence on any closed subinterval strictly between 505/1032 and 85/171, these primes have a **genuine period-three unit phase** and neither earlier periodic orbit can realize it. The prime number theorem in the fixed class guarantees positive density along the chosen sequences. This is local unit-center feasibility; no common CRT upper bound or actual prime run follows.

### Finite grid replay

At k=13 and n=67,108,864, the prime p=32,953,231 provides a direct exact check. On its p-clock the allowed interval has cardinality 7,937,707, so the shift span may be at most 7,937,706. Take integer reciprocal phase (u_p=\lfloor38p/63\rfloor). The shift span is 7,879,295 (including the finite 1/2 displacement represented by (p+1)/2). Among the two adjacent grid points of each fixed and alternating center, the best span is 10,066,329. Four other primes in the same progression and normalized interval give the same strict separation. This is a check on the stated grid comparisons, not a replacement for the asymptotic proof.

The [complete sub-half grid test](https://github.com/eliottcassidy2000/math/blob/b9c7f843d7d87ef9941fa90d6e986ac65972ac95/research/gilbreath-power-four-complete-prime-grid-test-below-half.md) justifies exhaustion by these periodic charts at separated asymptotic margins. The finite example above only makes the claimed comparison among the indicated named neighboring chart points.
