# Exact joint spectrum of freely chosen direct/companion collision pairs

**Theorem (Dickson only for simultaneous prime realizations).** For any finite list of integers `a_i≥1, b_i≥3`, there are distinct large prime pairs `d_i, r_i=2d_i+1` and infinitely many primes `P≡1 mod 840` with `P≡−1 mod d_i r_i` whose full unordered row counts at `d_i,r_i` are exactly `(a_i,b_i)`, simultaneously. This concerns freely chosen ports, not every preassigned collision graph. The unconditional companion floor of three is the [Erdős/other peer floor](https://github.com/eliottcassidy2000/math/commit/8e049ae0ff75d4875cd99f445f76dffa2fd47870); the contribution here is every point above it, independently, including the counts missing from fixed-port formulas such as [11→23](https://github.com/eliottcassidy2000/math/commit/04edb03cbae05e4ba88de0a349183ecb9b4f0b2b).

## 1. Readout and forced factors

At residual `r` set `X=(P+r)/4` and `N=PX`. The full row count is half the number of centered divisor ratios `D/N≡−1 mod r`, where `D|N²`. Indeed `Y=(D+N)/r` and `Z=(N²/D+N)/r`; division by the unordered swap is free at odd r>1 since the fixed ratio 1 is not −1. All residues here are units. If `d,r=2d+1` are both forced direct ports, `d|X` and the three ratios `P,2d,X/d²` qualify on the hard class. The last differs from the second up to inversion because `3|X` but `3∤2d` and `3∤d`; it differs from P since P is coprime to X. This lower bound does not need primality of either port. The direct row has at least one ratio pair from P.

## 2. A tunable collision, not an inert padded row

For chosen integers `v≥1,e≥0,h∈{3,−1},s∈{0,1}`, factor the companion X as `2^v·3·d·λ^e·T`, distinct listed primes, omitting λ for e=0. Choose `λ≡(−1)^s 2^h mod r`; the remaining prime then has `T≡(−1)^(se)·2^(−v−1−he)·3^(−1) mod r`, by `d≡−1/2` and `X≡−1/4`. Let centered exponents on 2,3,d,λ,T,P be `i,k,j,y,w,x`, respectively. For r sufficiently large relative to v,e, clearing the finitely many rational denominators makes the −1 condition equivalent to the exact tests

    k=w,
    i=j+(v+1)w−h(y−ew),
    x+j+s(y−ew) odd.

Here `|i|≤v, |y|≤e` and `k,j,w,x∈{−1,0,1}`. To justify the first two tests, a congruence between bounded signed rational products of powers of 2 and 3 is equality when r exceeds every nonzero cleared numerator in the finite box. Prime factorization then isolates the two exponents. The third test is the remaining sign. Given j,w,y, the weight is 2 if `j+s(y−ew)` is even, else 1, before reciprocal pairing. This is the exact full row conditional on the prescribed factorization, not a count of marked templates.

## 3. No missing integer ≥3

Use `e=v`. When h=3, w=1 forces y=e,j=−1 and w=−1 forces y=−e,j=1, with weight one each. For w=0 the allowed y satisfy `|j−3y|≤v`; the bound |y|≤e is redundant.

- With s=0 and v=3k,3k+1,3k+2 the outputs are 4k+2,4k+3,4k+4 respectively (v≥1). In the middle case y ranges over [−k,k] for every j. At the lower boundary one y is lost on each j=±1 row and at the upper boundary one is gained on each. Those rows have weight one.
- With s=1 and v=3k+1, the total weight for a given y summed over j is 4 for even y and 5 for odd y. The companion count is 9m+3 for k=2m and 9m+8 for k=2m+1. At v=3k the removed opposite contacts subtract 1 for k even and 2 for k odd. At v=3k+2 the added opposite contacts add 2 for k even and 1 for k odd. The resulting six progressions cover every integer ≥3 not congruent to 1 modulo 3.
- With h=−1,s=0, the weights for w=0 are `8v+2` in total. For w=1 the index i is j+1+y. The choices for j=−1,0,1 give `2v+1,2v,2v−1` values of y with weights 1,2,1. Hence w=1 contributes 8v, as does w=−1. The output is exactly 12v+1.

Together these cover every integer ≥3: the first two lines leave only integers congruent to 1 mod 12, and the last line fills all such integers above 1. No primality statement enters this lattice calculation.

## 4. Direct count and simultaneous CRT

Use the same v in the direct row, forcing `X_d=2^(v−1)·3·q^a·μ^f·U` with `q≡1, μ≡−1 mod d`. Then `U≡(−1)^(f+1)/(2^(v+1)·3)` mod d. In the bounded rational test at sufficiently large d, a nonzero centered U exponent z would force the 2-exponent to equal (v+1)z, beyond the available v−1. The 3-exponent is thereby zero. The remaining condition is x+y odd for P exponent x∈{−1,0,1} and μ exponent y∈[−f,f]. Thus the count is `(2a+1)·c_f`, where `c_f=(3f+2)/2` for f even and `(3f+1)/2` for f odd. This is [Euler's minus-phase lever](https://github.com/eliottcassidy2000/abstract-structures/commit/47cdee7ce4d4ab383f2867e0f17a58d875dc71b4) with the forced factors retained. The c_f hit exactly the positive integers not divisible by three, so take the desired power of two there and the remaining odd multiplier in 2a+1.

First choose the centers d_i and r_i in a common narrow dyadic band for the d_i, e.g. [H,1.1H]. For d_i impose
`d_i≡2^(v_i+1)−1 mod 2^(v_i+2)`, `d_i≡2 mod9`, and `d_i≡1` at every prime between 5 and max(2m+1,7), where m is the number of pairs. CRT gives distinct d_i=A t+c_i with a common A smooth on these frozen primes. The 2m forms d_i and 2d_i+1 are admissible: units at the frozen primes and ≤2m roots elsewhere. Dickson makes them simultaneously prime; taking t large makes the bands as narrow as needed. In particular the d_i and r_j are all distinct, and none of the ports divides any d_j−1 or r_j−1 except d_j|r_j−1. For d_i vs d_j−1 use parity and the fact that 2d_i>d_j−1; all other assertions follow from r_j−1=2d_j or size.

Next impose `P≡1` at a 2-power above all the forced powers and at 9 and the other frozen primes, and `P≡−1` at all d_i,r_i. This gives exact 2-valuations v_i−1 and v_i, and both 3-valuations exactly one (the sums P+d_i and P+r_i read 3 and 6 mod 9). At each d_i lift one more digit to avoid a second d_i at the companion. Choose distinct private q,μ,λ primes in their unit classes by Dirichlet, all above the ports. If their specified exponents are positive, impose each exact valuation with one extra digit. At every other row each private prime sees a nonzero difference of two ports. At each frozen prime the unused factors are units, and every normalized cofactor is a unit. This includes the shared direct/companion port: the sole coincidence d_i|r_i−1 is precisely the designated forced factor. With F_ρ denoting all the prescribed factors for row ρ, the 2m+1 integer linear forms P and `(P+ρ)/(4F_ρ)` are therefore admissible: unfrozen primes exceed 2m+1, and frozen primes have no zero. The forms have distinct roots and positive slopes. Dickson applied again gives the desired infinitely many P, discarding the finitely many coincidences among fixed primes and linear prime cofactors. This proves simultaneous independence for selected pairs on the hard progression.

## Source routes and limit

The [prime-power forced block](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos-straus-fixed-port-sieve/prime-power-forced-block.md) distinguishes independent valuation coordinates from duplicated modular tests. The [exact auxiliary collision ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/antipodal-divisor-transport/auxiliary-prime-exact-collision-ledger.md) distinguishes registration of a companion from its full multiplicity. The companion is deliberately not made invisible in this proof. Existing [Hadamard box embedding](https://github.com/eliottcassidy2000/math/commit/6edafd3451da1d06f4aa4b4194005638ff1f4eb2) certifies a floor when the cofactor is composite; varying the private phase and v gives exact coverage rather than just one sharp stratum. None of these statements shows that an arbitrary hard-class input has a successful row, the outstanding Erdős #242 target.
